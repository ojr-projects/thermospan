package main

import (
	"bufio"
	"crypto/sha256"
	"encoding/csv"
	"encoding/json"
	"fmt"
	"io"
	"math"
	"math/rand"
	"os"
	"path/filepath"
	"sort"
	"strconv"
	"strings"
	"sync"
	"time"
)

type Manifest struct {
	NTargetDEV   int              `json:"n_target_dev"`
	NDonorDEV    int              `json:"n_donor_dev"`
	NFeatures    int              `json:"n_features"`
	Blocks       map[string][]int `json:"blocks"`
	FeatureNames []string         `json:"feature_names"`
}

type BiophysDataset struct {
	IDs      []string
	Families []string
	MM       []int
	Y        []float64
	X        []float64 // row-major (N x P)
	N        int
	P        int
}

func assertVaultLocked(wsDir string) error {
	lockPath := filepath.Join(wsDir, "splits", ".vault_locked")
	if _, err := os.Stat(lockPath); err != nil {
		return fmt.Errorf("vault lock missing at %s: %w", lockPath, err)
	}
	return nil
}

func loadDevAllowedMap(splitTSV string) (map[string]string, error) {
	f, err := os.Open(splitTSV)
	if err != nil {
		return nil, err
	}
	defer f.Close()
	rd := csv.NewReader(f)
	rd.Comma = '\t'
	hdr, err := rd.Read()
	if err != nil {
		return nil, err
	}
	colIdx := map[string]int{}
	for i, h := range hdr {
		colIdx[h] = i
	}
	out := make(map[string]string)
	for {
		rec, err := rd.Read()
		if err == io.EOF {
			break
		}
		if err != nil {
			return nil, err
		}
		if rec[colIdx["split"]] != "DEV" {
			continue // Strict Line-1 Vault Guard
		}
		out[rec[colIdx["id"]]] = rec[colIdx["family_id"]]
	}
	return out, nil
}

func loadBiophysTSV(tsvPath, splitTSV string, nFeats int) (*BiophysDataset, error) {
	allowed, err := loadDevAllowedMap(splitTSV)
	if err != nil {
		return nil, err
	}
	f, err := os.Open(tsvPath)
	if err != nil {
		return nil, err
	}
	defer f.Close()
	sc := bufio.NewScanner(f)
	sc.Buffer(make([]byte, 1024*1024), 16*1024*1024)
	if !sc.Scan() {
		return nil, fmt.Errorf("empty tsv: %s", tsvPath)
	}
	hdr := strings.Split(strings.TrimRight(sc.Text(), "\r\n"), "\t")
	if len(hdr) != 6+nFeats {
		return nil, fmt.Errorf("%s expected %d cols, got %d", tsvPath, 6+nFeats, len(hdr))
	}
	ds := &BiophysDataset{P: nFeats}
	for sc.Scan() {
		parts := strings.Split(strings.TrimRight(sc.Text(), "\r\n"), "\t")
		if len(parts) != 6+nFeats {
			return nil, fmt.Errorf("bad row len %d", len(parts))
		}
		id := parts[0]
		fam, ok := allowed[id]
		if !ok || parts[1] != fam {
			return nil, fmt.Errorf("vault leak or mismatch on id=%s", id)
		}
		mm, err := strconv.Atoi(parts[4])
		if err != nil {
			return nil, err
		}
		y, err := strconv.ParseFloat(parts[5], 64)
		if err != nil {
			return nil, err
		}
		ds.IDs = append(ds.IDs, id)
		ds.Families = append(ds.Families, fam)
		ds.MM = append(ds.MM, mm)
		ds.Y = append(ds.Y, y)
		for j := 0; j < nFeats; j++ {
			v, err := strconv.ParseFloat(parts[6+j], 64)
			if err != nil {
				return nil, err
			}
			ds.X = append(ds.X, v)
		}
	}
	if err := sc.Err(); err != nil {
		return nil, err
	}
	ds.N = len(ds.Y)
	return ds, nil
}

func foldOfFamily(fam string, nFolds int) int {
	h := sha256.Sum256([]byte(fam))
	v := uint64(h[0])<<24 | uint64(h[1])<<16 | uint64(h[2])<<8 | uint64(h[3])
	return int(v % uint64(nFolds))
}

func subsetColsRows(X []float64, totalP int, rowIdx []int, cols []int) []float64 {
	p := len(cols)
	out := make([]float64, len(rowIdx)*p)
	for k, ri := range rowIdx {
		src := X[ri*totalP : (ri+1)*totalP]
		dst := out[k*p : (k+1)*p]
		for j, cj := range cols {
			dst[j] = src[cj]
		}
	}
	return out
}

func subsetVec(v []float64, rowIdx []int) []float64 {
	out := make([]float64, len(rowIdx))
	for k, ri := range rowIdx {
		out[k] = v[ri]
	}
	return out
}

type AblationMetrics struct {
	Model          string    `json:"model"`
	Screen         string    `json:"screen"`
	NCols          int       `json:"n_cols"`
	LambdasSelected []float64 `json:"lambdas_selected"`
	AllConverged   bool      `json:"all_converged"`
	R2All          float64   `json:"r2_all"`
	RMSEAll        float64   `json:"rmse_all"`
	SpearmanAll    float64   `json:"spearman_all"`
	R2MM0          float64   `json:"r2_mm0"`
	RMSEMM0        float64   `json:"rmse_mm0"`
	SpearmanMM0    float64   `json:"spearman_mm0"`
	R2MM1          float64   `json:"r2_mm1"`
	RMSEMM1        float64   `json:"rmse_mm1"`
	SpearmanMM1    float64   `json:"spearman_mm1"`
	R2MM2          float64   `json:"r2_mm2"`
	DeltaR2All     float64   `json:"delta_r2_all_vs_m0"`
	DeltaR2AllCILo float64   `json:"delta_r2_all_ci_lo"`
	DeltaR2AllCIHi float64   `json:"delta_r2_all_ci_hi"`
	DeltaR2MM0     float64   `json:"delta_r2_mm0_vs_m0"`
	DeltaR2MM0CILo float64   `json:"delta_r2_mm0_ci_lo"`
	DeltaR2MM0CIHi float64   `json:"delta_r2_mm0_ci_hi"`
	DeltaR2MM1     float64   `json:"delta_r2_mm1_vs_m0"`
	DeltaR2MM1CILo float64   `json:"delta_r2_mm1_ci_lo"`
	DeltaR2MM1CIHi float64   `json:"delta_r2_mm1_ci_hi"`
}

type CrossLoopMetrics struct {
	Model             string  `json:"model"`
	TrainScreen       string  `json:"train_screen"`
	TestScreen        string  `json:"test_screen"`
	NCols             int     `json:"n_cols"`
	ZeroShotRhoAll    float64 `json:"zero_shot_spearman_all"`
	ZeroShotRhoMM0    float64 `json:"zero_shot_spearman_mm0"`
	ZeroShotRhoMM1    float64 `json:"zero_shot_spearman_mm1"`
	RecalR2All        float64 `json:"recal_1d_cv_r2_all"`
	RecalR2MM0        float64 `json:"recal_1d_cv_r2_mm0"`
	RecalR2MM1        float64 `json:"recal_1d_cv_r2_mm1"`
}

func stratifiedMetrics(ds *BiophysDataset, pred []float64) (r2All, rmseAll, rhoAll, r20, rmse0, rho0, r21, rmse1, rho1, r22 float64) {
	r2All = r2Score(ds.Y, pred)
	rmseAll = rmseScore(ds.Y, pred)
	rhoAll = spearmanR(ds.Y, pred)
	var y0, p0, y1, p1, y2, p2 []float64
	for i, mm := range ds.MM {
		switch mm {
		case 0:
			y0 = append(y0, ds.Y[i])
			p0 = append(p0, pred[i])
		case 1:
			y1 = append(y1, ds.Y[i])
			p1 = append(p1, pred[i])
		case 2:
			y2 = append(y2, ds.Y[i])
			p2 = append(p2, pred[i])
		}
	}
	if len(y0) > 1 {
		r20 = r2Score(y0, p0)
		rmse0 = rmseScore(y0, p0)
		rho0 = spearmanR(y0, p0)
	}
	if len(y1) > 1 {
		r21 = r2Score(y1, p1)
		rmse1 = rmseScore(y1, p1)
		rho1 = spearmanR(y1, p1)
	}
	if len(y2) > 1 {
		r22 = r2Score(y2, p2)
	}
	return
}

func nestedRidgeSIM(Xtr []float64, famTr []string, yTr []float64, nTr, p int, l2Grid []float64) (AdditiveSIMModel, float64) {
	if len(l2Grid) == 1 {
		return FitAdditiveSIM(Xtr, nTr, p, yTr, 9, 6, l2Grid[0], 1e-4), l2Grid[0]
	}
	const kIn = 3
	inFolds := make([]int, nTr)
	for i, fam := range famTr {
		inFolds[i] = foldOfFamily(fam+"::in", kIn)
	}
	bestLam := l2Grid[0]
	bestSSE := math.Inf(1)
	for _, lam := range l2Grid {
		sse := 0.0
		for kf := 0; kf < kIn; kf++ {
			var trI, teI []int
			for i := 0; i < nTr; i++ {
				if inFolds[i] == kf {
					teI = append(teI, i)
				} else {
					trI = append(trI, i)
				}
			}
			if len(trI) < 10 || len(teI) == 0 {
				continue
			}
			xSubTr := make([]float64, len(trI)*p)
			ySubTr := make([]float64, len(trI))
			for k, ri := range trI {
				copy(xSubTr[k*p:(k+1)*p], Xtr[ri*p:(ri+1)*p])
				ySubTr[k] = yTr[ri]
			}
			xSubTe := make([]float64, len(teI)*p)
			for k, ri := range teI {
				copy(xSubTe[k*p:(k+1)*p], Xtr[ri*p:(ri+1)*p])
			}
			m := FitAdditiveSIM(xSubTr, len(trI), p, ySubTr, 9, 4, lam, 1e-4)
			mu, _ := m.Predict(xSubTe, len(teI), p)
			for k, ri := range teI {
				d := yTr[ri] - mu[k]
				sse += d * d
			}
		}
		if sse < bestSSE {
			bestSSE = sse
			bestLam = lam
		}
	}
	finalModel := FitAdditiveSIM(Xtr, nTr, p, yTr, 9, 6, bestLam, 1e-4)
	return finalModel, bestLam
}

func run10FoldAblation(ds *BiophysDataset, screen string, specs []struct {
	name   string
	cols   []int
	l2Grid []float64
}) ([]AblationMetrics, map[string][]float64) {
	const nFolds = 10
	folds := make([]int, ds.N)
	for i, fam := range ds.Families {
		folds[i] = foldOfFamily(fam, nFolds)
	}
	preds := make(map[string][]float64, len(specs))
	lams := make(map[string][]float64, len(specs))
	convs := make(map[string]bool, len(specs))

	for _, sp := range specs {
		pred := make([]float64, ds.N)
		lamVec := make([]float64, nFolds)
		allConv := true
		var mu sync.Mutex
		var wg sync.WaitGroup
		sem := make(chan struct{}, 6)
		for f := 0; f < nFolds; f++ {
			wg.Add(1)
			go func(fold int) {
				defer wg.Done()
				sem <- struct{}{}
				defer func() { <-sem }()
				var trIdx, teIdx []int
				var famTr []string
				for i := 0; i < ds.N; i++ {
					if folds[i] == fold {
						teIdx = append(teIdx, i)
					} else {
						trIdx = append(trIdx, i)
						famTr = append(famTr, ds.Families[i])
					}
				}
				Xtr := subsetColsRows(ds.X, ds.P, trIdx, sp.cols)
				Xte := subsetColsRows(ds.X, ds.P, teIdx, sp.cols)
				yTr := subsetVec(ds.Y, trIdx)
				m, chosenLam := nestedRidgeSIM(Xtr, famTr, yTr, len(trIdx), len(sp.cols), sp.l2Grid)
				pTe, _ := m.Predict(Xte, len(teIdx), len(sp.cols))
				mu.Lock()
				for k, ri := range teIdx {
					pred[ri] = pTe[k]
				}
				lamVec[fold] = chosenLam
				if !m.Converged {
					allConv = false
				}
				mu.Unlock()
			}(f)
		}
		wg.Wait()
		preds[sp.name] = pred
		lams[sp.name] = lamVec
		convs[sp.name] = allConv
		r2A, _, _, r20, _, _, r21, _, _, r22 := stratifiedMetrics(ds, pred)
		fmt.Printf("[%s] done %-20s | cols=%3d | all=%.4f | mm0=%.4f | mm1=%.4f | mm2=%.4f\n", screen, sp.name, len(sp.cols), r2A, r20, r21, r22)
	}

	// Family-clustered bootstrap for delta R2 CIs vs specs[0] (M0)
	baseName := specs[0].name
	basePred := preds[baseName]
	famToRows := map[string][]int{}
	var famList []string
	for i, fam := range ds.Families {
		if _, ok := famToRows[fam]; !ok {
			famList = append(famList, fam)
		}
		famToRows[fam] = append(famToRows[fam], i)
	}
	sort.Strings(famList)

	bootCI := func(pred []float64, mmFilter int) (lo, hi float64) {
		const B = 1000
		rng := rand.New(rand.NewSource(42))
		deltas := make([]float64, B)
		nf := len(famList)
		for b := 0; b < B; b++ {
			var idx []int
			for k := 0; k < nf; k++ {
				rows := famToRows[famList[rng.Intn(nf)]]
				for _, r := range rows {
					if mmFilter < 0 || ds.MM[r] == mmFilter {
						idx = append(idx, r)
					}
				}
			}
			if len(idx) < 5 {
				deltas[b] = 0
				continue
			}
			yt := subsetVec(ds.Y, idx)
			yp := subsetVec(pred, idx)
			yb := subsetVec(basePred, idx)
			deltas[b] = r2Score(yt, yp) - r2Score(yt, yb)
		}
		sort.Float64s(deltas)
		return deltas[24], deltas[974]
	}

	out := make([]AblationMetrics, 0, len(specs))
	r2AllB, _, _, r20B, _, _, r21B, _, _, _ := stratifiedMetrics(ds, basePred)
	for i, sp := range specs {
		pred := preds[sp.name]
		r2A, rmA, rhA, r20, rm0, rh0, r21, rm1, rh1, r22 := stratifiedMetrics(ds, pred)
		var loA, hiA, lo0, hi0, lo1, hi1 float64
		if i > 0 {
			loA, hiA = bootCI(pred, -1)
			lo0, hi0 = bootCI(pred, 0)
			lo1, hi1 = bootCI(pred, 1)
		}
		out = append(out, AblationMetrics{
			Model: sp.name, Screen: screen, NCols: len(sp.cols),
			LambdasSelected: lams[sp.name], AllConverged: convs[sp.name],
			R2All: r2A, RMSEAll: rmA, SpearmanAll: rhA,
			R2MM0: r20, RMSEMM0: rm0, SpearmanMM0: rh0,
			R2MM1: r21, RMSEMM1: rm1, SpearmanMM1: rh1,
			R2MM2: r22,
			DeltaR2All: r2A - r2AllB, DeltaR2AllCILo: loA, DeltaR2AllCIHi: hiA,
			DeltaR2MM0: r20 - r20B, DeltaR2MM0CILo: lo0, DeltaR2MM0CIHi: hi0,
			DeltaR2MM1: r21 - r21B, DeltaR2MM1CILo: lo1, DeltaR2MM1CIHi: hi1,
		})
	}
	return out, preds
}

func evalCrossLoopTransfer(trainDS, testDS *BiophysDataset, trainName, testName, modelName string, cols []int, lam float64) CrossLoopMetrics {
	allTr := make([]int, trainDS.N)
	for i := range allTr {
		allTr[i] = i
	}
	allTe := make([]int, testDS.N)
	for i := range allTe {
		allTe[i] = i
	}
	Xtr := subsetColsRows(trainDS.X, trainDS.P, allTr, cols)
	Xte := subsetColsRows(testDS.X, testDS.P, allTe, cols)
	m := FitAdditiveSIM(Xtr, trainDS.N, len(cols), trainDS.Y, 9, 8, lam, 1e-4)
	_, etaTe := m.Predict(Xte, testDS.N, len(cols))

	var y0, e0, y1, e1 []float64
	for i, mm := range testDS.MM {
		if mm == 0 {
			y0 = append(y0, testDS.Y[i])
			e0 = append(e0, etaTe[i])
		} else if mm == 1 {
			y1 = append(y1, testDS.Y[i])
			e1 = append(e1, etaTe[i])
		}
	}

	// 10-fold family-disjoint CV ONLY for 1D spline recalibration link g(eta)
	const nF = 10
	folds := make([]int, testDS.N)
	for i, fam := range testDS.Families {
		folds[i] = foldOfFamily(fam, nF)
	}
	recalPred := make([]float64, testDS.N)
	for f := 0; f < nF; f++ {
		var trE, trY, teE []float64
		var teI []int
		for i := 0; i < testDS.N; i++ {
			if folds[i] == f {
				teE = append(teE, etaTe[i])
				teI = append(teI, i)
			} else {
				trE = append(trE, etaTe[i])
				trY = append(trY, testDS.Y[i])
			}
		}
		lk, em, es, ym, ys := Fit1DSplineRecalibration(trE, trY, 9, 1e-4)
		p := Eval1DSplineRecalibration(teE, lk, em, es, ym, ys)
		for k, ri := range teI {
			recalPred[ri] = p[k]
		}
	}
	r2A, _, _, r20, _, _, r21, _, _, _ := stratifiedMetrics(testDS, recalPred)
	return CrossLoopMetrics{
		Model: modelName, TrainScreen: trainName, TestScreen: testName, NCols: len(cols),
		ZeroShotRhoAll: spearmanR(testDS.Y, etaTe),
		ZeroShotRhoMM0: spearmanR(y0, e0),
		ZeroShotRhoMM1: spearmanR(y1, e1),
		RecalR2All: r2A, RecalR2MM0: r20, RecalR2MM1: r21,
	}
}

func runV005Ablation(wsDir, procDir string) error {
	t0 := time.Now()
	if err := assertVaultLocked(wsDir); err != nil {
		return err
	}
	rawMan, err := os.ReadFile(filepath.Join(procDir, "feature_blocks.json"))
	if err != nil {
		return err
	}
	var man Manifest
	if err := json.Unmarshal(rawMan, &man); err != nil {
		return err
	}
	targetDS, err := loadBiophysTSV(filepath.Join(procDir, "target_dev_biophys.tsv"), filepath.Join(wsDir, "splits", "target_splits.tsv"), man.NFeatures)
	if err != nil {
		return err
	}
	donorDS, err := loadBiophysTSV(filepath.Join(procDir, "donor_dev_biophys.tsv"), filepath.Join(wsDir, "splits", "donor_splits.tsv"), man.NFeatures)
	if err != nil {
		return err
	}
	fmt.Printf("Loaded Target DEV (%d x %d) and Donor DEV (%d x %d) in %.1fs\n", targetDS.N, targetDS.P, donorDS.N, donorDS.P, time.Since(t0).Seconds())

	concat := func(names ...string) []int {
		var out []int
		for _, nm := range names {
			out = append(out, man.Blocks[nm]...)
		}
		return out
	}
	rloopThermo := man.Blocks["F_RLOOP"][:26] // 10 NN thermo + 16 global dinuc counts
	fineGrid := []float64{1e-4, 3e-3, 3e-2, 0.3, 3.0}

	specs := []struct {
		name   string
		cols   []int
		l2Grid []float64
	}{
		{"M0_B54_Base", concat("B_54"), []float64{1e-4}},
		{"M0b_B54_Ridge", concat("B_54"), fineGrid},
		{"M1_B54_Ctrl", concat("B_54", "F_CTRL"), fineGrid},
		{"M2_B54_Fold", concat("B_54", "F_FOLD"), fineGrid},
		{"M3a_B54_RloopThermo", append(concat("B_54"), rloopThermo...), fineGrid},
		{"M3_B54_RloopFull", concat("B_54", "F_RLOOP"), fineGrid},
		{"M4_B54_HSG", concat("B_54", "F_HSG"), fineGrid},
		{"M5_B54_MM16", concat("B_54", "F_MM16"), fineGrid},
		{"M6_FullBiophysSIM", concat("B_54", "F_FOLD", "F_RLOOP", "F_HSG", "F_MM16"), fineGrid},
		{"M6_PlusCtrl", concat("B_54", "F_CTRL", "F_FOLD", "F_RLOOP", "F_HSG", "F_MM16"), fineGrid},
		{"LOBO_NoFold", concat("B_54", "F_RLOOP", "F_HSG", "F_MM16"), fineGrid},
		{"LOBO_NoRloop", concat("B_54", "F_FOLD", "F_HSG", "F_MM16"), fineGrid},
		{"LOBO_NoHSG", concat("B_54", "F_FOLD", "F_RLOOP", "F_MM16"), fineGrid},
		{"LOBO_NoMM16", concat("B_54", "F_FOLD", "F_RLOOP", "F_HSG"), fineGrid},
		{"PureBiophys_NoB54", concat("F_FOLD", "F_RLOOP", "F_HSG", "F_MM16"), fineGrid},
	}

	targetRes, targetPreds := run10FoldAblation(targetDS, "target", specs)
	donorRes, _ := run10FoldAblation(donorDS, "donor", specs)

	// Save Target OOF predictions of M0 & M6 for GBDT / diagnostics parity
	predOutPath := filepath.Join(wsDir, "results", "target_dev_sim_oof.tsv")
	pf, err := os.Create(predOutPath)
	if err != nil {
		return err
	}
	fmt.Fprintln(pf, "id\tfamily_id\tmm\ty\tpred_M0\tpred_M6")
	m0p := targetPreds["M0_B54_Base"]
	m6p := targetPreds["M6_FullBiophysSIM"]
	for i := 0; i < targetDS.N; i++ {
		fmt.Fprintf(pf, "%s\t%s\t%d\t%.8f\t%.8f\t%.8f\n", targetDS.IDs[i], targetDS.Families[i], targetDS.MM[i], targetDS.Y[i], m0p[i], m6p[i])
	}
	pf.Close()

	// Pillar 3: Cross-Loop Zero-Shot Transfer
	// Note exclude partner-specific HSG match cols (first 4 cols of F_HSG) from PureCanonical transfer or include full M6
	canonCols := concat("B_54", "F_FOLD", "F_RLOOP", "F_MM16")
	cross := []CrossLoopMetrics{
		evalCrossLoopTransfer(targetDS, donorDS, "Target_DEV", "Donor_DEV", "M0_B54_Base", concat("B_54"), 1e-4),
		evalCrossLoopTransfer(targetDS, donorDS, "Target_DEV", "Donor_DEV", "CanonBiophys_NoHSG", canonCols, 1.0),
		evalCrossLoopTransfer(targetDS, donorDS, "Target_DEV", "Donor_DEV", "M6_FullBiophys", concat("B_54", "F_FOLD", "F_RLOOP", "F_HSG", "F_MM16"), 1.0),
		evalCrossLoopTransfer(donorDS, targetDS, "Donor_DEV", "Target_DEV", "M0_B54_Base", concat("B_54"), 1e-4),
		evalCrossLoopTransfer(donorDS, targetDS, "Donor_DEV", "Target_DEV", "CanonBiophys_NoHSG", canonCols, 1.0),
		evalCrossLoopTransfer(donorDS, targetDS, "Donor_DEV", "Target_DEV", "M6_FullBiophys", concat("B_54", "F_FOLD", "F_RLOOP", "F_HSG", "F_MM16"), 1.0),
	}

	out := map[string]any{
		"target_dev_ablation": targetRes,
		"donor_dev_ablation":  donorRes,
		"cross_loop_transfer": cross,
		"compute_sec":         time.Since(t0).Seconds(),
	}
	resBytes, err := json.MarshalIndent(out, "", "  ")
	if err != nil {
		return err
	}
	outJSON := filepath.Join(wsDir, "results", "v005_biophys_ablation.json")
	if err := os.WriteFile(outJSON, resBytes, 0644); err != nil {
		return err
	}

	fmt.Println("\n=== TARGET DEV 10-FOLD ABLATION ===")
	for _, r := range targetRes {
		fmt.Printf("%-20s | cols=%3d | all=%.4f (d=%.4f [%.4f,%.4f]) | mm0=%.4f (d=%.4f [%.4f,%.4f]) | mm1=%.4f (d=%.4f [%.4f,%.4f])\n",
			r.Model, r.NCols, r.R2All, r.DeltaR2All, r.DeltaR2AllCILo, r.DeltaR2AllCIHi,
			r.R2MM0, r.DeltaR2MM0, r.DeltaR2MM0CILo, r.DeltaR2MM0CIHi,
			r.R2MM1, r.DeltaR2MM1, r.DeltaR2MM1CILo, r.DeltaR2MM1CIHi)
	}
	fmt.Println("\n=== DONOR DEV 10-FOLD ABLATION ===")
	for _, r := range donorRes {
		fmt.Printf("%-20s | cols=%3d | all=%.4f (d=%.4f [%.4f,%.4f]) | mm0=%.4f (d=%.4f [%.4f,%.4f]) | mm1=%.4f (d=%.4f [%.4f,%.4f])\n",
			r.Model, r.NCols, r.R2All, r.DeltaR2All, r.DeltaR2AllCILo, r.DeltaR2AllCIHi,
			r.R2MM0, r.DeltaR2MM0, r.DeltaR2MM0CILo, r.DeltaR2MM0CIHi,
			r.R2MM1, r.DeltaR2MM1, r.DeltaR2MM1CILo, r.DeltaR2MM1CIHi)
	}
	fmt.Println("\n=== CROSS-LOOP TRANSFER ===")
	for _, c := range cross {
		fmt.Printf("%-20s | %s -> %s | rho(all/0/1)=%.4f/%.4f/%.4f | recal_R2(all/0/1)=%.4f/%.4f/%.4f\n",
			c.Model, c.TrainScreen, c.TestScreen, c.ZeroShotRhoAll, c.ZeroShotRhoMM0, c.ZeroShotRhoMM1,
			c.RecalR2All, c.RecalR2MM0, c.RecalR2MM1)
	}
	fmt.Printf("\nSaved %s (%.1fs)\n", outJSON, time.Since(t0).Seconds())
	return nil
}
