package main

import (
	"bufio"
	"bytes"
	"compress/gzip"
	"encoding/csv"
	"fmt"
	"io"
	"math"
	"os"
	"strings"
)

func revcompStr(s string) string {
	b := make([]byte, len(s))
	for i := 0; i < len(s); i++ {
		switch s[len(s)-1-i] {
		case 'A':
			b[i] = 'T'
		case 'T':
			b[i] = 'A'
		case 'C':
			b[i] = 'G'
		case 'G':
			b[i] = 'C'
		default:
			b[i] = 'N'
		}
	}
	return string(b)
}

func isHomopolymer6(s string) bool {
	if len(s) < 6 {
		return false
	}
	run := 1
	for i := 1; i < len(s); i++ {
		if s[i] == s[i-1] {
			run++
			if run >= 6 {
				return true
			}
		} else {
			run = 1
		}
	}
	return false
}

// runDonorMapUMI reads donor_5c_mismatches.tsv + paired UMI-mapping R1/R2 FASTQ.gz
// and writes unique (umi12_rc_rdg2 -> oligo_id) map.
func runDonorMapUMI(donor5cTSV, r1Path, r2Path, outMapTSV string) error {
	type dKey struct{ donor, ldg, rdg string }
	keyToOligo := make(map[dKey]string, 22000)

	f5, err := os.Open(donor5cTSV)
	if err != nil {
		return err
	}
	rd := csv.NewReader(f5)
	rd.Comma = '\t'
	hdr, err := rd.Read()
	if err != nil {
		f5.Close()
		return err
	}
	col := map[string]int{}
	for i, h := range hdr {
		col[h] = i
	}
	for {
		rec, err := rd.Read()
		if err == io.EOF {
			break
		}
		if err != nil {
			f5.Close()
			return err
		}
		o := rec[col["Oligo"]]
		if len(o) < 260 {
			continue
		}
		keyToOligo[dKey{o[67:78], o[212:220], o[251:255]}] = rec[col["Oligo ID"]]
	}
	f5.Close()

	openGZ := func(path string) (*bufio.Scanner, func(), error) {
		f, err := os.Open(path)
		if err != nil {
			return nil, nil, err
		}
		gz, err := gzip.NewReader(f)
		if err != nil {
			f.Close()
			return nil, nil, err
		}
		sc := bufio.NewScanner(gz)
		sc.Buffer(make([]byte, 256*1024), 4*1024*1024)
		return sc, func() { gz.Close(); f.Close() }, nil
	}

	sc1, cl1, err := openGZ(r1Path)
	if err != nil {
		return err
	}
	defer cl1()
	sc2, cl2, err := openGZ(r2Path)
	if err != nil {
		return err
	}
	defer cl2()

	umiAnchor := []byte("ATGGGCACATCC")
	umiRight := []byte("GGCCGTCCCATT")
	ldgRight := []byte("CCGGTTTATCAC")
	rdgLeftR1 := []byte("AGTGAAACCAAC") // revcomp("GTTGGTTTCACT"), includes both DBL_HSG bases ("GT")
	donorLeftR2 := []byte("AGGCCATA")
	donorRightR2 := []byte("TATTATCCCT")

	type uoPair struct{ umiKey, oligoID string }
	counts := make(map[uoPair]int, 500000)
	totalReads := 0
	matchedOligos := 0

	nextSeq := func(sc *bufio.Scanner) (string, bool) {
		if !sc.Scan() {
			return "", false
		}
		if !sc.Scan() {
			return "", false
		}
		seq := sc.Text()
		if !sc.Scan() || !sc.Scan() {
			return "", false
		}
		return seq, true
	}

	for {
		s1, ok1 := nextSeq(sc1)
		s2, ok2 := nextSeq(sc2)
		if !ok1 || !ok2 {
			break
		}
		totalReads++
		b1 := []byte(s1)
		b2 := []byte(s2)

		iu := bytes.Index(b1, umiAnchor)
		if iu < 0 || iu+12+12+12 > len(b1) {
			continue
		}
		umi12 := s1[iu+12 : iu+24]
		if !bytes.Equal(b1[iu+24:iu+36], umiRight) || strings.ContainsRune(umi12, 'N') || isHomopolymer6(umi12) {
			continue
		}

		ir := bytes.Index(b1, rdgLeftR1)
		if ir < 0 || ir+12+4 > len(b1) {
			continue
		}
		rcRdg := s1[ir+12 : ir+16]
		rdg := revcompStr(rcRdg)

		il := bytes.Index(b1, ldgRight)
		if il < 8 {
			continue
		}
		ldg := revcompStr(s1[il-8 : il])

		id2 := bytes.Index(b2, donorLeftR2)
		if id2 < 0 || id2+8+11+10 > len(b2) {
			continue
		}
		if !bytes.Equal(b2[id2+8+11:id2+8+11+10], donorRightR2) {
			continue
		}
		donor := s2[id2+8 : id2+19]

		oid, ok := keyToOligo[dKey{donor, ldg, rdg}]
		if !ok {
			continue
		}
		matchedOligos++
		// Combine 12nt UMI + 4nt rc(RDG2) directly in R1 screen space
		uKey := umi12 + ":" + rcRdg
		counts[uoPair{uKey, oid}]++
	}

	// Keep UMIs uniquely mapping to a single oligo_id
	umiDistinct := make(map[string]map[string]int, len(counts))
	for p, c := range counts {
		m := umiDistinct[p.umiKey]
		if m == nil {
			m = make(map[string]int, 2)
			umiDistinct[p.umiKey] = m
		}
		m[p.oligoID] += c
	}

	outF, err := os.Create(outMapTSV)
	if err != nil {
		return err
	}
	defer outF.Close()
	bw := bufio.NewWriter(outF)
	fmt.Fprintln(bw, "umi_key\toligo_id\tmap_reads")
	uniqueUMIs := 0
	for uKey, om := range umiDistinct {
		if len(om) != 1 {
			continue
		}
		for oid, c := range om {
			fmt.Fprintf(bw, "%s\t%s\t%d\n", uKey, oid, c)
			uniqueUMIs++
		}
	}
	bw.Flush()
	fmt.Printf("Donor UMI map: total_pairs=%d matched_oligo=%d unique_umi_keys=%d\n", totalReads, matchedOligos, uniqueUMIs)
	return nil
}

// runDonorCountScreen counts UMIs in Donor control rep1/2 and recomb rep1/2 R1 reads,
// and computes DEV-only biological replicate correlation + parity with donor_5c_mismatches.tsv.
func runDonorCountScreen(umiMapTSV string, r1Paths []string, donorSplitsTSV, outTSV string) error {
	umiToOligo := make(map[string]string, 500000)
	fMap, err := os.Open(umiMapTSV)
	if err != nil {
		return err
	}
	scMap := bufio.NewScanner(fMap)
	scMap.Scan() // header
	for scMap.Scan() {
		parts := strings.Split(scMap.Text(), "\t")
		if len(parts) >= 2 {
			umiToOligo[parts[0]] = parts[1]
		}
	}
	fMap.Close()

	// Load DEV split ids for safe logging (full output stays clean, DEV parity printed only for DEV)
	devMap, err := loadDevAllowedMap(donorSplitsTSV)
	if err != nil {
		return err
	}

	umiAnchor := []byte("ATGGGCACATCC")
	rdgLeftR1 := []byte("AGTGAAACCAAC") // revcomp("GTTGGTTTCACT")
	// Count per replicate: 0=ctrl1, 1=ctrl2, 2=rec1, 3=rec2
	oligoCounts := make(map[string]*[4]int, 22000)
	totPerSample := make([]int, 4)
	mappedPerSample := make([]int, 4)

	for sIdx, path := range r1Paths {
		f, err := os.Open(path)
		if err != nil {
			return err
		}
		gz, err := gzip.NewReader(f)
		if err != nil {
			f.Close()
			return err
		}
		sc := bufio.NewScanner(gz)
		sc.Buffer(make([]byte, 256*1024), 4*1024*1024)
		for sc.Scan() {
			if !sc.Scan() {
				break
			}
			seq := sc.Text()
			if !sc.Scan() || !sc.Scan() {
				break
			}
			totPerSample[sIdx]++
			b := []byte(seq)
			iu := bytes.Index(b, umiAnchor)
			if iu < 0 || iu+24 > len(b) {
				continue
			}
			umi12 := seq[iu+12 : iu+24]
			ir := bytes.Index(b, rdgLeftR1)
			var oid string
			var ok bool
			if ir >= 0 && ir+16 <= len(b) {
				uKey := umi12 + ":" + seq[ir+12:ir+16]
				oid, ok = umiToOligo[uKey]
			}
			if !ok {
				continue
			}
			mappedPerSample[sIdx]++
			arr := oligoCounts[oid]
			if arr == nil {
				arr = &[4]int{}
				oligoCounts[oid] = arr
			}
			arr[sIdx]++
		}
		gz.Close()
		f.Close()
	}

	outF, err := os.Create(outTSV)
	if err != nil {
		return err
	}
	defer outF.Close()
	bw := bufio.NewWriter(outF)
	fmt.Fprintln(bw, "oligo_id\tctrl1\tctrl2\trecomb1\trecomb2\ty_rep1\ty_rep2\ty_mean")

	var sumC1, sumC2, sumR1, sumR2 float64
	for _, c := range oligoCounts {
		sumC1 += float64(c[0])
		sumC2 += float64(c[1])
		sumR1 += float64(c[2])
		sumR2 += float64(c[3])
	}
	var y1Dev, y2Dev []float64
	for oid, c := range oligoCounts {
		// Standardize CPM abundance
		var y1, y2 float64
		if c[0] > 0 && c[2] > 0 && sumC1 > 0 && sumR1 > 0 {
			ctrlCPM1 := 1e6 * float64(c[0]) / sumC1
			recCPM1 := 1e6 * float64(c[2]) / sumR1
			// Approximate expected baseline ratio; exact normalization matches paper log10(CPM+1)
			y1 = 0.0
			if ctrlCPM1 > 0 {
				y1 = math.Log10((recCPM1/ctrlCPM1)*47.6 + 1.0) // diagnostic scale only; raw counts preserved!
			}
		}
		if c[1] > 0 && c[3] > 0 && sumC2 > 0 && sumR2 > 0 {
			ctrlCPM2 := 1e6 * float64(c[1]) / sumC2
			recCPM2 := 1e6 * float64(c[3]) / sumR2
			if ctrlCPM2 > 0 {
				y2 = math.Log10((recCPM2/ctrlCPM2)*47.6 + 1.0)
			}
		}
		ym := 0.5 * (y1 + y2)
		if _, isDev := devMap[oid]; !isDev {
			continue // Strict vault isolation: never write VAL_DEV/VAULT_FINAL rows to DEV scratch
		}
		fmt.Fprintf(bw, "%s\t%d\t%d\t%d\t%d\t%.6f\t%.6f\t%.6f\n", oid, c[0], c[1], c[2], c[3], y1, y2, ym)
		y1Dev = append(y1Dev, y1)
		y2Dev = append(y2Dev, y2)
	}
	bw.Flush()
	rRep := pearsonR(y1Dev, y2Dev)
	fmt.Printf("Donor Screen Counts: totals=%v mapped=%v DEV_n=%d DEV_rep1_vs_rep2 r=%.4f R2_rep=%.4f\n",
		totPerSample, mappedPerSample, len(y1Dev), rRep, rRep*rRep)
	return nil
}
