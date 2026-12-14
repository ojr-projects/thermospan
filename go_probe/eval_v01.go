package main

import (
	"encoding/json"
	"fmt"
	"math"
	"math/rand"
	"os"
	"path/filepath"
	"sort"
	"strings"
	"sync"
	"time"
)

type V01ModelResult struct {
	Model          string  `json:"model"`
	Screen         string  `json:"screen"`
	NCols          int     `json:"n_cols"`
	AllConverged   bool    `json:"all_converged"`
	R2All          float64 `json:"r2_all"`
	RMSEAll        float64 `json:"rmse_all"`
	SpearmanAll    float64 `json:"spearman_all"`
	R2MM0          float64 `json:"r2_mm0"`
	SpearmanMM0    float64 `json:"spearman_mm0"`
	R2MM1          float64 `json:"r2_mm1"`
	SpearmanMM1    float64 `json:"spearman_mm1"`
	R2MM2          float64 `json:"r2_mm2"`
	ZeroBrier      float64 `json:"zero_brier"`
	ActiveAUROC    float64 `json:"active_auroc"`
	DeltaR2All     float64 `json:"delta_r2_all_vs_m6_v005"`
	DeltaR2MM0     float64 `json:"delta_r2_mm0_vs_m6_v005"`
	DeltaR2MM1     float64 `json:"delta_r2_mm1_vs_m6_v005"`
	DeltaR2MM0CILo float64 `json:"delta_r2_mm0_ci_lo"`
	DeltaR2MM0CIHi float64 `json:"delta_r2_mm0_ci_hi"`
}

type FeatureWeightEntry struct {
	Name   string  `json:"name"`
	StdW   float64 `json:"std_weight"`
	AbsW   float64 `json:"abs_weight"`
	Mean   float64 `json:"col_mean"`
	Std    float64 `json:"col_std"`
	OrigIx int     `json:"orig_col_idx"`
}

type SerializedHeroModel struct {
	Screen        string               `json:"screen"`
	ColIndices    []int                `json:"col_indices"`
	FeatureNames  []string             `json:"feature_names"`
	Model         AdditiveSIMModel     `json:"sim_model"`
	TopWeights    []FeatureWeightEntry `json:"top_weights_sorted"`
	LamCore       float64              `json:"lam_core"`
	LamSparse     float64              `json:"lam_sparse"`
}

func computeBinaryAUROC(yGt0 []bool, scores []float64) float64 {
	type pair struct {
		s   float64
		pos bool
	}
	arr := make([]pair, len(scores))
	nPos, nNeg := 0, 0
	for i, s := range scores {
		arr[i] = pair{s, yGt0[i]}
		if yGt0[i] {
			nPos++
		} else {
			nNeg++
		}
	}
	if nPos == 0 || nNeg == 0 {
		return 0.5
	}
	sort.Slice(arr, func(i, j int) bool { return arr[i].s < arr[j].s })
	rankSumPos := 0.0
	i := 0
	for i < len(arr) {
		j := i
		for j+1 < len(arr) && arr[j+1].s == arr[i].s {
			j++
		}
		avgRank := 0.5*float64(i+j) + 1.0
		for k := i; k <= j; k++ {
			if arr[k].pos {
				rankSumPos += avgRank
			}
		}
		i = j + 1
	}
	return (rankSumPos - float64(nPos)*(float64(nPos)+1.0)/2.0) / float64(nPos*nNeg)
}

func augmentInteractions(ds *BiophysDataset, names []string) (*BiophysDataset, []string, map[string]int) {
	nameToIdx := make(map[string]int, len(names))
	for i, nm := range names {
		nameToIdx[nm] = i
	}
	iOpen := nameToIdx["fold_dg_open_both"]
	iRna := nameToIdx["rloop_dg_rnadna_tot"]
	extra := []string{"hinge_dg_open_5", "hinge_dg_open_8", "inter_dg_open_x_rnadna", "quad_dg_open_sq", "quad_rnadna_sq"}
	newP := ds.P + len(extra)
	newX := make([]float64, ds.N*newP)
	for i := 0; i < ds.N; i++ {
		copy(newX[i*newP:i*newP+ds.P], ds.X[i*ds.P:(i+1)*ds.P])
		dgO := ds.X[i*ds.P+iOpen]
		dgR := ds.X[i*ds.P+iRna]
		h5 := 0.0
		if dgO > 5.0 {
			h5 = dgO - 5.0
		}
		h8 := 0.0
		if dgO > 8.0 {
			h8 = dgO - 8.0
		}
		newX[i*newP+ds.P+0] = h5
		newX[i*newP+ds.P+1] = h8
		newX[i*newP+ds.P+2] = dgO * dgR
		newX[i*newP+ds.P+3] = dgO * dgO
		newX[i*newP+ds.P+4] = dgR * dgR
	}
	newNames := append(append([]string(nil), names...), extra...)
	newIdx := make(map[string]int, len(newNames))
	for i, nm := range newNames {
		newIdx[nm] = i
	}
	outDS := &BiophysDataset{
		IDs: ds.IDs, Families: ds.Families, MM: ds.MM, Y: ds.Y,
		X: newX, N: ds.N, P: newP,
	}
	return outDS, newNames, newIdx
}

func buildPrunedColsAndGroups(names []string, addInteractions bool) (cols []int, isSparse []bool, prunedNames []string) {
	for idx, nm := range names {
		if strings.HasPrefix(nm, "ctrl_") {
			continue
		}
		if !addInteractions && (strings.HasPrefix(nm, "hinge_") || strings.HasPrefix(nm, "inter_") || strings.HasPrefix(nm, "quad_")) {
			continue
		}
		// Prune exact linear redundancies across blocks
		switch nm {
		case "fold_mfe_minus_efe",
			"rloop_dg_rnadna_tot", "rloop_dg_dnadna_tot",
			"rloop_ddg_left", "rloop_ddg_right", "rloop_ddg_tot",
			"rloop_dg_rnadna_arm_diff",
			"hsg_p6_purine", "hsg_p7_purine",
			"mm16_wobble_exact_rGdT", "mm16_wobble_exact_rUdG":
			continue
		}
		if strings.HasPrefix(nm, "rloop_dinuc_") ||
			strings.HasPrefix(nm, "hsg_p6p7_") ||
			strings.HasPrefix(nm, "mm16_global_") ||
			(strings.HasPrefix(nm, "rloop_step") && strings.HasSuffix(nm, "_TT")) {
			continue
		}
		// Drop b54_g*_is_mm/is_wobble/is_purine when mm16_g* is present? Keep b54 mononucleotide + coarse mm flags as core ridge,
		// OR drop exact b54_g*_is_mm since it's the exact sum of the 12 mm16_g* indicators (is_wobble/is_purine have wrong left-arm polarity vs F_MM16 anyway!).
		if strings.HasPrefix(nm, "b54_") && strings.HasSuffix(nm, "_is_mm") {
			continue
		}
		sp := strings.HasPrefix(nm, "rloop_step") || (strings.HasPrefix(nm, "mm16_g") && !strings.HasPrefix(nm, "mm16_global"))
		cols = append(cols, idx)
		isSparse = append(isSparse, sp)
		prunedNames = append(prunedNames, nm)
	}
	return cols, isSparse, prunedNames
}

func buildPhysicsInvariantCols(names []string) []int {
	var cols []int
	for idx, nm := range names {
		if strings.HasPrefix(nm, "fold_") && !strings.HasPrefix(nm, "fold_punp_pos") && nm != "fold_mfe_minus_efe" {
			cols = append(cols, idx)
		} else if nm == "rloop_dg_rnadna_left" || nm == "rloop_dg_rnadna_right" ||
			nm == "rloop_dg_dnadna_left" || nm == "rloop_dg_dnadna_right" ||
			(strings.HasPrefix(nm, "rloop_dinuc_") && !strings.HasSuffix(nm, "_TT")) {
			cols = append(cols, idx)
		} else if strings.HasPrefix(nm, "mm16_global_") ||
			(strings.HasPrefix(nm, "mm16_") && !strings.HasPrefix(nm, "mm16_g") && !strings.HasPrefix(nm, "mm16_wobble")) {
			cols = append(cols, idx)
		}
	}
	return cols
}

func makeL2Vec(isSparse []bool, lamCore, lamSparse float64) []float64 {
	v := make([]float64, len(isSparse))
	for i, sp := range isSparse {
		if sp {
			v[i] = lamSparse
		} else {
			v[i] = lamCore
		}
	}
	return v
}

func nestedBlockL2SIM(Xtr []float64, famTr []string, yTr []float64, nTr, p int, isSparse []bool, gridCore, gridSparse []float64) (AdditiveSIMModel, float64, float64) {
	const kIn = 3
	inFolds := make([]int, nTr)
	for i, fam := range famTr {
		inFolds[i] = foldOfFamily(fam+"::v01in", kIn)
	}
	bestC, bestS := gridCore[0], gridSparse[0]
	bestSSE := math.Inf(1)
	for _, lc := range gridCore {
		for _, ls := range gridSparse {
			l2 := makeL2Vec(isSparse, lc, ls)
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
				xTr := make([]float64, len(trI)*p)
				ySub := make([]float64, len(trI))
				for k, ri := range trI {
					copy(xTr[k*p:(k+1)*p], Xtr[ri*p:(ri+1)*p])
					ySub[k] = yTr[ri]
				}
				xTe := make([]float64, len(teI)*p)
				for k, ri := range teI {
					copy(xTe[k*p:(k+1)*p], Xtr[ri*p:(ri+1)*p])
				}
				m := FitAdditiveSIMBlockL2(xTr, len(trI), p, ySub, 9, 4, l2, 1e-4)
				mu, _ := m.Predict(xTe, len(teI), p)
				for k, ri := range teI {
					d := yTr[ri] - mu[k]
					sse += d * d
				}
			}
			if sse < bestSSE {
				bestSSE = sse
				bestC = lc
				bestS = ls
			}
		}
	}
	l2Fin := makeL2Vec(isSparse, bestC, bestS)
	fin := FitAdditiveSIMBlockL2(Xtr, nTr, p, yTr, 9, 6, l2Fin, 1e-4)
	return fin, bestC, bestS
}

func evalV01ModelCV(ds *BiophysDataset, screen, name string, cols []int, isSparse []bool, useTobit bool, gridCore, gridSparse []float64, refM6Pred []float64) (V01ModelResult, []float64) {
	const nFolds = 10
	folds := make([]int, ds.N)
	for i, fam := range ds.Families {
		folds[i] = foldOfFamily(fam, nFolds)
	}
	pred := make([]float64, ds.N)
	pAct := make([]float64, ds.N)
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
			var trI, teI []int
			var famTr []string
			for i := 0; i < ds.N; i++ {
				if folds[i] == fold {
					teI = append(teI, i)
				} else {
					trI = append(trI, i)
					famTr = append(famTr, ds.Families[i])
				}
			}
			Xtr := subsetColsRows(ds.X, ds.P, trI, cols)
			Xte := subsetColsRows(ds.X, ds.P, teI, cols)
			yTr := subsetVec(ds.Y, trI)
			var pTe, actTe []float64
			var conv bool
			if !useTobit {
				m, _, _ := nestedBlockL2SIM(Xtr, famTr, yTr, len(trI), len(cols), isSparse, gridCore, gridSparse)
				pTe, _ = m.Predict(Xte, len(teI), len(cols))
				actTe = pTe
				conv = m.Converged
			} else {
				// Use best Gaussian (lamCore, lamSparse) for fair block regularization, then fit left-censored Tobit
				_, bestC, bestS := nestedBlockL2SIM(Xtr, famTr, yTr, len(trI), len(cols), isSparse, gridCore, gridSparse)
				l2 := makeL2Vec(isSparse, bestC, bestS)
				tm := FitTobitSIMBlockL2(Xtr, len(trI), len(cols), yTr, 9, 5, l2, 1e-4)
				pTe, _, actTe = tm.Predict(Xte, len(teI), len(cols))
				conv = tm.Converged
			}
			mu.Lock()
			for k, ri := range teI {
				pred[ri] = pTe[k]
				pAct[ri] = actTe[k]
			}
			if !conv {
				allConv = false
			}
			mu.Unlock()
		}(f)
	}
	wg.Wait()

	r2A, rmA, rhA, r20, _, rh0, r21, _, rh1, r22 := stratifiedMetrics(ds, pred)
	yGt0 := make([]bool, ds.N)
	brier := 0.0
	for i, y := range ds.Y {
		yGt0[i] = y > 1e-9
		prob := pAct[i]
		if !useTobit {
			// For Gaussian pred, clip to [0,1] only for proxy comparison if needed; AUROC is rank-based!
			if prob < 0 {
				prob = 0
			} else if prob > 1 {
				prob = 1
			}
		}
		tVal := 0.0
		if yGt0[i] {
			tVal = 1.0
		}
		d := prob - tVal
		brier += d * d
	}
	brier /= float64(ds.N)
	auroc := computeBinaryAUROC(yGt0, pAct)

	var dA, d0, d1, lo0, hi0 float64
	if len(refM6Pred) == ds.N {
		refA, _, _, ref0, _, _, ref1, _, _, _ := stratifiedMetrics(ds, refM6Pred)
		dA, d0, d1 = r2A-refA, r20-ref0, r21-ref1

		famToRows := map[string][]int{}
		var famList []string
		for i, fam := range ds.Families {
			if _, ok := famToRows[fam]; !ok {
				famList = append(famList, fam)
			}
			famToRows[fam] = append(famToRows[fam], i)
		}
		sort.Strings(famList)
		rng := rand.New(rand.NewSource(42))
		deltas := make([]float64, 1000)
		nf := len(famList)
		for b := 0; b < 1000; b++ {
			var idx []int
			for k := 0; k < nf; k++ {
				for _, r := range famToRows[famList[rng.Intn(nf)]] {
					if ds.MM[r] == 0 {
						idx = append(idx, r)
					}
				}
			}
			yt := subsetVec(ds.Y, idx)
			deltas[b] = r2Score(yt, subsetVec(pred, idx)) - r2Score(yt, subsetVec(refM6Pred, idx))
		}
		sort.Float64s(deltas)
		lo0, hi0 = deltas[24], deltas[974]
	}

	res := V01ModelResult{
		Model: name, Screen: screen, NCols: len(cols), AllConverged: allConv,
		R2All: r2A, RMSEAll: rmA, SpearmanAll: rhA,
		R2MM0: r20, SpearmanMM0: rh0, R2MM1: r21, SpearmanMM1: rh1, R2MM2: r22,
		ZeroBrier: brier, ActiveAUROC: auroc,
		DeltaR2All: dA, DeltaR2MM0: d0, DeltaR2MM1: d1, DeltaR2MM0CILo: lo0, DeltaR2MM0CIHi: hi0,
	}
	fmt.Printf("[%s] %-22s | conv=%v | all=%.4f | mm0=%.4f (d=%.4f [%.4f,%.4f]) | mm1=%.4f | mm2=%.4f | auc=%.4f\n",
		screen, name, allConv, r2A, r20, d0, lo0, hi0, r21, r22, auroc)
	return res, pred
}

func serializeFullHero(ds *BiophysDataset, screen string, cols []int, colNames []string, isSparse []bool, gridCore, gridSparse []float64) SerializedHeroModel {
	allI := make([]int, ds.N)
	for i := range allI {
		allI[i] = i
	}
	Xsub := subsetColsRows(ds.X, ds.P, allI, cols)
	m, lamC, lamS := nestedBlockL2SIM(Xsub, ds.Families, ds.Y, ds.N, len(cols), isSparse, gridCore, gridSparse)
	var ws []FeatureWeightEntry
	for j, bVal := range m.B {
		ws = append(ws, FeatureWeightEntry{
			Name: colNames[j], StdW: bVal, AbsW: math.Abs(bVal),
			Mean: m.ColMean[j], Std: m.ColStd[j], OrigIx: cols[j],
		})
	}
	sort.Slice(ws, func(i, j int) bool { return ws[i].AbsW > ws[j].AbsW })
	return SerializedHeroModel{
		Screen: screen, ColIndices: cols, FeatureNames: colNames,
		Model: m, TopWeights: ws, LamCore: lamC, LamSparse: lamS,
	}
}

func runV01Upgrades(wsDir, procDir string) error {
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
	tDS0, err := loadBiophysTSV(filepath.Join(procDir, "target_dev_biophys.tsv"), filepath.Join(wsDir, "splits", "target_splits.tsv"), man.NFeatures)
	if err != nil {
		return err
	}
	dDS0, err := loadBiophysTSV(filepath.Join(procDir, "donor_dev_biophys.tsv"), filepath.Join(wsDir, "splits", "donor_splits.tsv"), man.NFeatures)
	if err != nil {
		return err
	}
	tDS, namesAug, _ := augmentInteractions(tDS0, man.FeatureNames)
	dDS, _, _ := augmentInteractions(dDS0, man.FeatureNames)

	colsPruned, spPruned, namesPruned := buildPrunedColsAndGroups(namesAug, false)
	colsInter, spInter, namesInter := buildPrunedColsAndGroups(namesAug, true)
	colsPhysInv := buildPhysicsInvariantCols(man.FeatureNames)
	fmt.Printf("v0.1 cols: Pruned=%d | Pruned+HingeInteract=%d | PhysInvariant=%d\n", len(colsPruned), len(colsInter), len(colsPhysInv))

	gridCore := []float64{1e-3, 1e-2, 1e-1}
	gridSparse := []float64{3e-2, 3e-1, 1.0, 5.0}

	// Load reference v0.05 M6 Target OOF for direct delta comparison? Or run M6_Pruned_BlockL2 as clean v0.1 base!
	var resAll []V01ModelResult
	for _, sc := range []struct {
		name string
		ds   *BiophysDataset
	}{{"target", tDS}, {"donor", dDS}} {
		rBase, predBase := evalV01ModelCV(sc.ds, sc.name, "M6_Pruned_BlockL2", colsPruned, spPruned, false, gridCore, gridSparse, nil)
		rInt, _ := evalV01ModelCV(sc.ds, sc.name, "M6_HingeInteract", colsInter, spInter, false, gridCore, gridSparse, predBase)
		rTob, _ := evalV01ModelCV(sc.ds, sc.name, "Tobit_M6_Pruned", colsPruned, spPruned, true, gridCore, gridSparse, predBase)
		resAll = append(resAll, rBase, rInt, rTob)
	}

	// Physics-Invariant Zero-Shot Cross-Loop Transfer (Target <-> Donor)
	crossInv := []CrossLoopMetrics{
		evalCrossLoopTransfer(tDS0, dDS0, "Target_DEV", "Donor_DEV", "PhysicsInvariant_57", colsPhysInv, 0.3),
		evalCrossLoopTransfer(dDS0, tDS0, "Donor_DEV", "Target_DEV", "PhysicsInvariant_57", colsPhysInv, 0.3),
	}
	fmt.Println("\n=== PHYSICS-INVARIANT CROSS-LOOP TRANSFER ===")
	for _, c := range crossInv {
		fmt.Printf("%-22s | %s -> %s | rho(all/0/1)=%.4f/%.4f/%.4f | recal_R2(all/0/1)=%.4f/%.4f/%.4f\n",
			c.Model, c.TrainScreen, c.TestScreen, c.ZeroShotRhoAll, c.ZeroShotRhoMM0, c.ZeroShotRhoMM1,
			c.RecalR2All, c.RecalR2MM0, c.RecalR2MM1)
	}

	// Fit & export full DEV hero models (M6_HingeInteract vs M6_Pruned_BlockL2 -> pick HingeInteract if helpful or Pruned cleanly; export both!)
	heroT := serializeFullHero(tDS, "target", colsInter, namesInter, spInter, gridCore, gridSparse)
	heroD := serializeFullHero(dDS, "donor", colsInter, namesInter, spInter, gridCore, gridSparse)

	fmt.Println("\n=== TOP 15 BIOPHYSICAL WEIGHTS (TARGET HERO) ===")
	for k := 0; k < 15 && k < len(heroT.TopWeights); k++ {
		w := heroT.TopWeights[k]
		fmt.Printf("  %2d. %-30s std_w=%+.4f\n", k+1, w.Name, w.StdW)
	}
	fmt.Println("\n=== TOP 15 BIOPHYSICAL WEIGHTS (DONOR HERO) ===")
	for k := 0; k < 15 && k < len(heroD.TopWeights); k++ {
		w := heroD.TopWeights[k]
		fmt.Printf("  %2d. %-30s std_w=%+.4f\n", k+1, w.Name, w.StdW)
	}
	_ = namesPruned

	outUpgrade := map[string]any{
		"models":              resAll,
		"cross_loop_invariant": crossInv,
		"compute_sec":         time.Since(t0).Seconds(),
	}
	if b, err := json.MarshalIndent(outUpgrade, "", "  "); err == nil {
		os.WriteFile(filepath.Join(wsDir, "results", "v01_biophys_upgrade.json"), b, 0644)
	}
	heroBundle := map[string]any{
		"target_hero": heroT,
		"donor_hero":  heroD,
	}
	if b, err := json.MarshalIndent(heroBundle, "", "  "); err == nil {
		os.WriteFile(filepath.Join(wsDir, "results", "v01_hero_weights.json"), b, 0644)
	}
	fmt.Printf("\nDONE v0.1 Go upgrades in %.1fs\n", time.Since(t0).Seconds())
	return nil
}

func runExportM0(wsDir, procDir string) error {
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
	tDS0, err := loadBiophysTSV(filepath.Join(procDir, "target_dev_biophys.tsv"), filepath.Join(wsDir, "splits", "target_splits.tsv"), man.NFeatures)
	if err != nil {
		return err
	}
	dDS0, err := loadBiophysTSV(filepath.Join(procDir, "donor_dev_biophys.tsv"), filepath.Join(wsDir, "splits", "donor_splits.tsv"), man.NFeatures)
	if err != nil {
		return err
	}
	b54Cols := man.Blocks["B_54"]
	b54Names := man.FeatureNames[:len(b54Cols)]
	sp := make([]bool, len(b54Cols))
	fitOne := func(ds *BiophysDataset, sc string) SerializedHeroModel {
		allI := make([]int, ds.N)
		for i := range allI {
			allI[i] = i
		}
		Xsub := subsetColsRows(ds.X, ds.P, allI, b54Cols)
		l2 := make([]float64, len(b54Cols))
		for j := range l2 {
			l2[j] = 1e-4
		}
		m := FitAdditiveSIMBlockL2(Xsub, ds.N, len(b54Cols), ds.Y, 9, 8, l2, 1e-4)
		return SerializedHeroModel{Screen: sc, ColIndices: b54Cols, FeatureNames: b54Names, Model: m, LamCore: 1e-4, LamSparse: 1e-4}
	}
	_ = sp
	bundle := map[string]any{
		"target_m0": fitOne(tDS0, "target"),
		"donor_m0":  fitOne(dDS0, "donor"),
	}
	b, err := json.MarshalIndent(bundle, "", "  ")
	if err != nil {
		return err
	}
	return os.WriteFile(filepath.Join(wsDir, "results", "v01_m0_weights.json"), b, 0644)
}
