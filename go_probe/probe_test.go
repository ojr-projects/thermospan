package main

import (
	"fmt"
	"math"
	"math/rand"
	"os"
	"path/filepath"
	"strings"
	"testing"
)

func TestAdditiveSIMFiniteDiffAndSyntheticRecovery(t *testing.T) {
	rng := rand.New(rand.NewSource(12345))
	n, p := 600, 40
	X := make([]float64, n*p)
	bTrue := make([]float64, p)
	for j := 0; j < 8; j++ {
		bTrue[j] = float64(j+1) * 0.25
		if j%2 == 1 {
			bTrue[j] = -bTrue[j]
		}
	}
	bn := norm2(bTrue)
	for j := range bTrue {
		bTrue[j] /= bn
	}
	y := make([]float64, n)
	for i := 0; i < n; i++ {
		eta := 0.0
		for j := 0; j < p; j++ {
			v := rng.NormFloat64()
			X[i*p+j] = v
			eta += v * bTrue[j]
		}
		latent := 0.4 + 1.2*eta + rng.NormFloat64()*0.15
		if latent < 0 {
			latent = 0
		}
		y[i] = math.Pow(latent, 1.3)
	}

	// 1. Verify spline derivative analytically vs finite differences
	etaGrid := []float64{-2.3, -0.9, 0.0, 0.7, 2.4}
	knots := []float64{-1.2, -0.3, 0.4, 1.3}
	B0, dB0, m := splineBasisAndDeriv(etaGrid, knots)
	eps := 1e-6
	etaPlus := make([]float64, len(etaGrid))
	etaMinus := make([]float64, len(etaGrid))
	for i := range etaGrid {
		etaPlus[i] = etaGrid[i] + eps
		etaMinus[i] = etaGrid[i] - eps
	}
	Bp, _, _ := splineBasisAndDeriv(etaPlus, knots)
	Bm, _, _ := splineBasisAndDeriv(etaMinus, knots)
	maxErr := 0.0
	for i := range etaGrid {
		for j := 0; j < m; j++ {
			fd := (Bp[i*m+j] - Bm[i*m+j]) / (2 * eps)
			err := math.Abs(fd - dB0[i*m+j])
			if err > maxErr {
				maxErr = err
			}
		}
	}
	if maxErr > 1e-5 {
		t.Fatalf("spline FD deriv mismatch: %g (B0 len %d)", maxErr, len(B0))
	}

	// 2. Verify regularized AdditiveSIM recovers planted signal cleanly with high-p noise
	mod := FitAdditiveSIM(X, n, p, y, 9, 6, 0.05, 1e-4)
	if !mod.Converged {
		t.Fatalf("AdditiveSIM did not converge")
	}
	pred, _ := mod.Predict(X, n, p)
	r2 := r2Score(y, pred)
	if r2 < 0.90 {
		t.Fatalf("unexpectedly low R2 on synthetic floor+power SIM: %.4f", r2)
	}
	cos := math.Abs(dot(mod.B, bTrue))
	if cos < 0.95 {
		t.Fatalf("weight cosine similarity too low: %.4f", cos)
	}
	t.Logf("Synthetic sparse SIM recovery: R2=%.4f, cos=%.4f, FD_maxErr=%.2e", r2, cos, maxErr)
}

func TestDonorRevcompAndHomopol(t *testing.T) {
	if got := revcompStr("ACAG"); got != "CTGT" {
		t.Fatalf("revcomp mismatch: %s", got)
	}
	if !isHomopolymer6("ACGTAAAAAAAC") || isHomopolymer6("ACGTAAACGT") {
		t.Fatalf("homopolymer detector bug")
	}
	// Verify R1 anchor extraction against a genuine IS621 Donor DEV oligo substring
	// Oligo[200:267]: GTGATAAACCGG (ldgLeft) + CACCGATC (LDG,8) + ATGGACCGGTTTTCCCGGTAATCCGT (26) + ATTT (4) + G (1) + GCAG (rcRDG1,4) + GT (HSG,2) + TGGTTTCACT (10)
	oligoSub := "GTGATAAACCGGCACCGATCATGGACCGGTTTTCCCGGTAATCCGTATTTGGCAGGTTGGTTTCACT"
	r1 := revcompStr(oligoSub)
	rdgLeftR1 := "AGTGAAACCAAC"
	ldgRight := "CCGGTTTATCAC"
	ir := -1
	for i := 0; i+len(rdgLeftR1) <= len(r1); i++ {
		if r1[i:i+len(rdgLeftR1)] == rdgLeftR1 {
			ir = i
			break
		}
	}
	if ir < 0 || ir+16 > len(r1) {
		t.Fatalf("rdgLeftR1 not found in revcomp(oligoSub): %s", r1)
	}
	rcRdg := r1[ir+12 : ir+16]
	if got := revcompStr(rcRdg); got != "GCAG" {
		t.Fatalf("expected rc(RDG1)=GCAG, got %s (rcRdg=%s)", got, rcRdg)
	}
	il := -1
	for i := 0; i+len(ldgRight) <= len(r1); i++ {
		if r1[i:i+len(ldgRight)] == ldgRight {
			il = i
			break
		}
	}
	if il < 8 {
		t.Fatalf("ldgRight not found in revcomp(oligoSub): %s", r1)
	}
	if got := revcompStr(r1[il-8 : il]); got != "CACCGATC" {
		t.Fatalf("expected LDG=CACCGATC, got %s", got)
	}
}

func TestTobitGradientsAndCensoredRecovery(t *testing.T) {
	rng := rand.New(rand.NewSource(999))
	n, p := 700, 30
	X := make([]float64, n*p)
	bTrue := make([]float64, p)
	for j := 0; j < 6; j++ {
		bTrue[j] = float64(6-j) * 0.3
		if j%2 == 1 {
			bTrue[j] = -bTrue[j]
		}
	}
	bn := norm2(bTrue)
	for j := range bTrue {
		bTrue[j] /= bn
	}
	y := make([]float64, n)
	nZero := 0
	for i := 0; i < n; i++ {
		eta := 0.0
		for j := 0; j < p; j++ {
			v := rng.NormFloat64()
			X[i*p+j] = v
			eta += v * bTrue[j]
		}
		latent := 0.25 + 1.0*eta + rng.NormFloat64()*0.35
		if latent <= 0 {
			latent = 0
			nZero++
		}
		y[i] = latent
	}
	if nZero < 150 {
		t.Fatalf("expected >=150 censored points, got %d", nZero)
	}

	// 1. Central FD check on both tobitSplineNLLAndGrad and tobitIndexNLLAndGrad
	knots := []float64{-1.0, -0.3, 0.4, 1.1}
	etaTmp := make([]float64, n)
	for i := 0; i < n; i++ {
		etaTmp[i] = 0.8 * X[i*p]
	}
	B, _, m := splineBasisAndDeriv(etaTmp, knots)
	colScale := make([]float64, m)
	for j := range colScale {
		colScale[j] = 1.0
	}
	th := make([]float64, m+1)
	th[0] = 0.3
	th[1] = 0.7
	th[m] = math.Log(0.5)
	_, gradSp := tobitSplineNLLAndGrad(B, n, m, colScale, y, 1e-3, th)
	eps := 1e-6
	maxErrSp := 0.0
	for j := range th {
		tp := append([]float64(nil), th...)
		tm := append([]float64(nil), th...)
		tp[j] += eps
		tm[j] -= eps
		fp, _ := tobitSplineNLLAndGrad(B, n, m, colScale, y, 1e-3, tp)
		fm, _ := tobitSplineNLLAndGrad(B, n, m, colScale, y, 1e-3, tm)
		fd := (fp - fm) / (2 * eps)
		if e := math.Abs(fd - gradSp[j]); e > maxErrSp {
			maxErrSp = e
		}
	}
	if maxErrSp > 1e-5 {
		t.Fatalf("Tobit spline FD gradient error too large: %g", maxErrSp)
	}

	gRaw := make([]float64, m)
	gRaw[0] = 0.3
	gRaw[1] = 0.8
	lk := SplineLink{Knots: knots, GRaw: gRaw, ColScale: colScale}
	l2 := make([]float64, p)
	for j := range l2 {
		l2[j] = 0.05
	}
	bvTh := make([]float64, p+1)
	copy(bvTh[:p], bTrue)
	bvTh[p] = math.Log(0.45)
	_, gradIdx := tobitIndexNLLAndGrad(X, n, p, y, lk, l2, bvTh)
	maxErrIdx := 0.0
	for j := range bvTh {
		tp := append([]float64(nil), bvTh...)
		tm := append([]float64(nil), bvTh...)
		tp[j] += eps
		tm[j] -= eps
		fp, _ := tobitIndexNLLAndGrad(X, n, p, y, lk, l2, tp)
		fm, _ := tobitIndexNLLAndGrad(X, n, p, y, lk, l2, tm)
		fd := (fp - fm) / (2 * eps)
		if e := math.Abs(fd - gradIdx[j]); e > maxErrIdx {
			maxErrIdx = e
		}
	}
	if maxErrIdx > 1e-5 {
		t.Fatalf("Tobit index FD gradient error too large: %g", maxErrIdx)
	}

	// 2. Fit TobitSIMBlockL2 on censored data
	l2Block := make([]float64, p)
	for j := range l2Block {
		if j < 6 {
			l2Block[j] = 0.005
		} else {
			l2Block[j] = 0.05
		}
	}
	tm := FitTobitSIMBlockL2(X, n, p, y, 9, 5, l2Block, 1e-4)
	pred, _, pAct := tm.Predict(X, n, p)
	r2 := r2Score(y, pred)
	cos := math.Abs(dot(tm.B, bTrue))
	if r2 < 0.80 || cos < 0.94 {
		t.Fatalf("Tobit recovery failed: r2=%.4f cos=%.4f pAct[0]=%.3f", r2, cos, pAct[0])
	}
	t.Logf("Tobit (~%d%% zero) recovery: R2=%.4f cos=%.4f sig=%.3f FD=(%.2e,%.2e)", nZero*100/n, r2, cos, tm.Sigma, maxErrSp, maxErrIdx)
}

func TestV02DampedNewtonAndSplineDeriv2(t *testing.T) {
	// 1. Verify splineBasisDeriv2 first and second derivatives vs central finite differences
	etaGrid := []float64{-2.3, -0.9, 0.0, 0.7, 2.4}
	knots := []float64{-1.2, -0.3, 0.4, 1.3}
	B0, dB0, ddB0, m := splineBasisDeriv2(etaGrid, knots)
	eps := 1e-5
	etaP := make([]float64, len(etaGrid))
	etaM := make([]float64, len(etaGrid))
	for i := range etaGrid {
		etaP[i] = etaGrid[i] + eps
		etaM[i] = etaGrid[i] - eps
	}
	Bp, dBp, _, _ := splineBasisDeriv2(etaP, knots)
	Bm, dBm, _, _ := splineBasisDeriv2(etaM, knots)
	maxE1, maxE2 := 0.0, 0.0
	for i := range etaGrid {
		for j := 0; j < m; j++ {
			fd1 := (Bp[i*m+j] - Bm[i*m+j]) / (2 * eps)
			fd2 := (dBp[i*m+j] - dBm[i*m+j]) / (2 * eps)
			if e := math.Abs(fd1 - dB0[i*m+j]); e > maxE1 {
				maxE1 = e
			}
			if e := math.Abs(fd2 - ddB0[i*m+j]); e > maxE2 {
				maxE2 = e
			}
		}
	}
	if maxE1 > 1e-5 || maxE2 > 1e-5 || len(B0) == 0 {
		t.Fatalf("splineDeriv2 FD mismatch: d1=%.2e d2=%.2e", maxE1, maxE2)
	}

	// 2. Verify Damped Newton parity (w=nil vs w=1), convergence, 3x headroom (< 40 nit), and recovery
	rng := rand.New(rand.NewSource(777))
	n, p := 450, 25
	X := make([]float64, n*p)
	bTrue := make([]float64, p)
	for j := 0; j < 5; j++ {
		bTrue[j] = float64(5-j) * 0.4
	}
	bn := norm2(bTrue)
	for j := range bTrue {
		bTrue[j] /= bn
	}
	y := make([]float64, n)
	wOnes := make([]float64, n)
	wHet := make([]float64, n)
	for i := 0; i < n; i++ {
		eta := 0.0
		for j := 0; j < p; j++ {
			v := rng.NormFloat64()
			X[i*p+j] = v
			eta += v * bTrue[j]
		}
		noiseSD := 0.1
		wHet[i] = 10.0
		if i%3 == 0 {
			noiseSD = 1.2
			wHet[i] = 0.2
		}
		lat := 0.3 + eta + rng.NormFloat64()*noiseSD
		if lat < 0 {
			lat = 0
		}
		y[i] = lat
		wOnes[i] = 1.0
	}
	l2 := make([]float64, p)
	for j := range l2 {
		l2[j] = 0.02
	}
	mNil := FitWeightedSIMBlockL2(X, n, p, y, nil, 9, 6, l2, 1e-4, 120, 1e-7)
	mOne := FitWeightedSIMBlockL2(X, n, p, y, wOnes, 9, 6, l2, 1e-4, 120, 1e-7)
	if !mNil.Converged || !mOne.Converged || mNil.MaxNit*3 > 120 || mOne.MaxNit*3 > 120 {
		t.Fatalf("Damped Newton convergence/headroom failed: nil=(%v,%d) one=(%v,%d)", mNil.Converged, mNil.MaxNit, mOne.Converged, mOne.MaxNit)
	}
	maxBdiff := 0.0
	for j := 0; j < p; j++ {
		if d := math.Abs(mNil.B[j] - mOne.B[j]); d > maxBdiff {
			maxBdiff = d
		}
	}
	if maxBdiff > 1e-10 {
		t.Fatalf("w=nil vs w=1 parity diff too large: %g", maxBdiff)
	}
	mW := FitWeightedSIMBlockL2(X, n, p, y, wHet, 9, 6, l2, 1e-4, 120, 1e-7)
	if !mW.Converged || mW.MaxNit*3 > 120 || math.Abs(dot(mW.B, bTrue)) < 0.96 {
		t.Fatalf("weighted Damped Newton SIM failed: conv=%v nit=%d cos=%.4f", mW.Converged, mW.MaxNit, math.Abs(dot(mW.B, bTrue)))
	}
	fracPos, minSl := CheckSplineMonotonicity(mW.Link)
	if fracPos < 0.70 {
		t.Fatalf("spline link overly non-monotone: fracPos=%.3f minSlope=%.4f", fracPos, minSl)
	}
	t.Logf("v0.2 Damped Newton tests passed (maxNit=%d/%d/%d, FD=(%.2e,%.2e), maxBdiff=%.2e)", mNil.MaxNit, mOne.MaxNit, mW.MaxNit, maxE1, maxE2, maxBdiff)
}

// TestOracleFailPermutedOutcomes verifies that permuting outcomes across sequence families
// causes the SIM evaluator to fail cleanly (OOF R^2 <= 0.02, zero false discovery).
func TestOracleFailPermutedOutcomes(t *testing.T) {
	rng := rand.New(rand.NewSource(20261213))
	nFams, perFam, p := 60, 10, 30
	n := nFams * perFam
	X := make([]float64, n*p)
	bTrue := make([]float64, p)
	for j := 0; j < 6; j++ {
		bTrue[j] = float64(6-j) * 0.3
	}
	bn := norm2(bTrue)
	for j := range bTrue {
		bTrue[j] /= bn
	}
	famY := make([]float64, nFams)
	for f := 0; f < nFams; f++ {
		baseEta := 0.0
		famFeat := make([]float64, p)
		for j := 0; j < p; j++ {
			famFeat[j] = rng.NormFloat64()
			baseEta += famFeat[j] * bTrue[j]
		}
		famY[f] = baseEta
		for k := 0; k < perFam; k++ {
			i := f*perFam + k
			for j := 0; j < p; j++ {
				X[i*p+j] = famFeat[j] + 0.15*rng.NormFloat64()
			}
		}
	}
	// Family-level permutation of outcomes breaks X -> Y signal while preserving cluster structure
	perm := rng.Perm(nFams)
	yPerm := make([]float64, n)
	for f := 0; f < nFams; f++ {
		yBase := math.Max(0.0, 0.4+famY[perm[f]])
		for k := 0; k < perFam; k++ {
			yPerm[f*perFam+k] = yBase + 0.1*rng.NormFloat64()
		}
	}
	l2 := make([]float64, p)
	for j := range l2 {
		l2[j] = 0.05
	}
	oof := make([]float64, n)
	for fold := 0; fold < 5; fold++ {
		var tr, te []int
		for f := 0; f < nFams; f++ {
			for k := 0; k < perFam; k++ {
				i := f*perFam + k
				if f%5 == fold {
					te = append(te, i)
				} else {
					tr = append(tr, i)
				}
			}
		}
		cols := make([]int, p)
		for j := range cols {
			cols[j] = j
		}
		Xtr := subsetColsRows(X, p, tr, cols)
		Xte := subsetColsRows(X, p, te, cols)
		mod := FitWeightedSIMBlockL2(Xtr, len(tr), p, subsetVec(yPerm, tr), nil, 9, 6, l2, 1e-4, 120, 1e-7)
		pred, _ := mod.Predict(Xte, len(te), p)
		for idx, r := range te {
			oof[r] = pred[idx]
		}
	}
	r2Null := r2Score(yPerm, oof)
	if r2Null > 0.02 {
		t.Fatalf("oracle-fail expected null permuted OOF R2 <= 0.02, got %.4f", r2Null)
	}
	t.Logf("Oracle-fail permuted-outcome check passed: OOF R2=%.4f (<= 0.02)", r2Null)
}

// TestVaultGuardRejectsHoldoutID verifies loadBiophysTSV immediately hard-errors if any
// VAL_DEV or VAULT_FINAL ID appears inside a DEV feature TSV.
func TestVaultGuardRejectsHoldoutID(t *testing.T) {
	dir := t.TempDir()
	splitPath := filepath.Join(dir, "splits.tsv")
	tsvPath := filepath.Join(dir, "dev.tsv")
	splitTxt := "id\tfamily_id\tsplit\n" +
		"id_dev_1\tfam_a\tDEV\n" +
		"id_val_1\tfam_b\tVAL_DEV\n" +
		"id_vault_1\tfam_c\tVAULT_FINAL\n"
	if err := os.WriteFile(splitPath, []byte(splitTxt), 0644); err != nil {
		t.Fatal(err)
	}
	tsvTxt := "id\tfamily_id\tdna\tloop\tmm\ty\tf0\tf1\n" +
		"id_dev_1\tfam_a\tAAAA\tAAAA\t0\t1.2\t0.1\t0.2\n" +
		"id_val_1\tfam_b\tAAAA\tAAAA\t0\t0.0\t0.1\t0.2\n"
	if err := os.WriteFile(tsvPath, []byte(tsvTxt), 0644); err != nil {
		t.Fatal(err)
	}
	if _, err := loadBiophysTSV(tsvPath, splitPath, 2); err == nil {
		t.Fatalf("expected loadBiophysTSV to reject VAL_DEV ID, got nil error")
	} else if !strings.Contains(fmt.Sprint(err), "vault leak") {
		t.Fatalf("expected 'vault leak' error message, got: %v", err)
	}
	// Also test VAULT_FINAL rejection
	tsvTxt2 := "id\tfamily_id\tdna\tloop\tmm\ty\tf0\tf1\n" +
		"id_vault_1\tfam_c\tAAAA\tAAAA\t0\t0.0\t0.1\t0.2\n"
	if err := os.WriteFile(tsvPath, []byte(tsvTxt2), 0644); err != nil {
		t.Fatal(err)
	}
	if _, err := loadBiophysTSV(tsvPath, splitPath, 2); err == nil {
		t.Fatalf("expected loadBiophysTSV to reject VAULT_FINAL ID, got nil error")
	}
}
