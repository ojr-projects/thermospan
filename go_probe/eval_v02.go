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

type V02ModelResult struct {
	Model           string  `json:"model"`
	Screen          string  `json:"screen"`
	NCols           int     `json:"n_cols"`
	AllConverged    bool    `json:"all_converged"`
	MaxNit          int     `json:"max_nit"`
	MaxIterCap      int     `json:"max_iter_cap"`
	CapHeadroom3x   bool    `json:"cap_headroom_3x"`
	R2All           float64 `json:"r2_all"`
	RMSEAll         float64 `json:"rmse_all"`
	SpearmanAll     float64 `json:"spearman_all"`
	R2MM0           float64 `json:"r2_mm0"`
	SpearmanMM0     float64 `json:"spearman_mm0"`
	R2MM1           float64 `json:"r2_mm1"`
	SpearmanMM1     float64 `json:"spearman_mm1"`
	R2MM2           float64 `json:"r2_mm2"`
	DeltaR2All      float64 `json:"delta_r2_all_vs_m0"`
	DeltaR2MM0      float64 `json:"delta_r2_mm0_vs_m0"`
	DeltaR2MM1      float64 `json:"delta_r2_mm1_vs_m0"`
	DeltaR2MM0CILo  float64 `json:"delta_r2_mm0_vs_m0_ci_lo"`
	DeltaR2MM0CIHi  float64 `json:"delta_r2_mm0_vs_m0_ci_hi"`
	DeltaVsHeroMM0  float64 `json:"delta_r2_mm0_vs_hero"`
	DeltaVsHeroCILo float64 `json:"delta_r2_mm0_vs_hero_ci_lo"`
	DeltaVsHeroCIHi float64 `json:"delta_r2_mm0_vs_hero_ci_hi"`
}

// buildV02ColsAndGroups constructs the Hierarchical Block-L2 feature sets on the 388-col
// augmented matrix (383 base + 5 nonlinear folding/R-loop terms), pruning exact duplicate
// sums and fold_efe (r = -0.999998 vs fold_dg_open_both) so penalized Hessians are cleanly SPD.
func buildV02ColsAndGroups(names []string, kind string) (cols []int, isSparse []bool, colNames []string) {
	nidx := make(map[string]int, len(names))
	for i, nm := range names {
		nidx[nm] = i
	}
	add := func(nm string, sp bool) {
		ix, ok := nidx[nm]
		if !ok {
			panic("missing column: " + nm)
		}
		cols = append(cols, ix)
		isSparse = append(isSparse, sp)
		colNames = append(colNames, nm)
	}

	dropFold := map[string]bool{
		"fold_efe": true, "fold_mfe_minus_efe": true, "fold_punp_right": true,
	}
	rloopFE := []string{
		"rloop_dg_rnadna_left", "rloop_dg_rnadna_right",
		"rloop_dg_dnadna_left", "rloop_dg_dnadna_right",
	}
	mmCore := []string{
		"mm16_flank_5p_gc", "mm16_flank_3p_gc", "mm16_flank_both_gc",
		"mm16_local3bp_dnadna_dg", "mm16_core_adjacent", "mm16_arm_distal_end",
	}
	nonlin := []string{
		"hinge_dg_open_5", "hinge_dg_open_8",
		"inter_dg_open_x_rnadna", "quad_dg_open_sq", "quad_rnadna_sq",
	}

	addB54 := func(dropIsMM bool) {
		for _, nm := range names {
			if strings.HasPrefix(nm, "b54_") {
				if dropIsMM && strings.HasSuffix(nm, "_is_mm") {
					continue
				}
				add(nm, false)
			}
		}
	}
	addFold := func() {
		for _, nm := range names {
			if strings.HasPrefix(nm, "fold_") && !dropFold[nm] {
				add(nm, false)
			}
		}
	}
	addRloopSteps := func() {
		for _, nm := range names {
			if strings.HasPrefix(nm, "rloop_step") && !strings.HasSuffix(nm, "_TT") {
				add(nm, true)
			}
		}
	}
	addMM16Pos := func() {
		for _, nm := range names {
			if strings.HasPrefix(nm, "mm16_g") && !strings.HasPrefix(nm, "mm16_global") {
				add(nm, true)
			}
		}
	}
	addCtrl := func() {
		for _, nm := range names {
			if strings.HasPrefix(nm, "ctrl_") {
				add(nm, false)
			}
		}
	}

	switch kind {
	case "m0":
		addB54(false)
	case "m2_fold":
		addB54(false)
		addFold()
	case "m3_rloop":
		addB54(false)
		for _, nm := range rloopFE {
			add(nm, false)
		}
		addRloopSteps()
	case "m5_mm16":
		addB54(true)
		for _, nm := range mmCore {
			add(nm, false)
		}
		addMM16Pos()
	case "hero":
		// 45 (B_54 excl is_mm) + 26 (F_FOLD) + 4 (R-loop FE) + 6 (MM16 flanks/core/distal) + 5 (nonlin) = 86 Core
		// + 105 (rloop_step excl TT) + 108 (mm16_g*) = 213 Sparse => 299 Total
		addB54(true)
		addFold()
		for _, nm := range rloopFE {
			add(nm, false)
		}
		for _, nm := range mmCore {
			add(nm, false)
		}
		for _, nm := range nonlin {
			add(nm, false)
		}
		addRloopSteps()
		addMM16Pos()
	case "hero_no_nonlin":
		// LOBO ablation dropping the 5 nonlinear competition/hinge terms (81 Core + 213 Sparse = 294 Total)
		addB54(true)
		addFold()
		for _, nm := range rloopFE {
			add(nm, false)
		}
		for _, nm := range mmCore {
			add(nm, false)
		}
		addRloopSteps()
		addMM16Pos()
	case "hero_plus_ctrl":
		addB54(true)
		addFold()
		for _, nm := range rloopFE {
			add(nm, false)
		}
		for _, nm := range mmCore {
			add(nm, false)
		}
		for _, nm := range nonlin {
			add(nm, false)
		}
		addCtrl()
		addRloopSteps()
		addMM16Pos()
	default:
		panic("unknown kind: " + kind)
	}
	return cols, isSparse, colNames
}

func nestedBlockL2SIMv02(Xtr []float64, famTr []string, yTr []float64, nTr, p int, isSparse []bool, gridCore, gridSparse []float64) (AdditiveSIMModel, float64, float64) {
	hasSparse := false
	for _, sp := range isSparse {
		if sp {
			hasSparse = true
			break
		}
	}
	effectiveSparse := gridSparse
	if !hasSparse && len(gridSparse) > 1 {
		effectiveSparse = gridSparse[:1]
	}
	if len(gridCore) == 1 && len(effectiveSparse) == 1 {
		l2 := makeL2Vec(isSparse, gridCore[0], effectiveSparse[0])
		fin := FitWeightedSIMBlockL2(Xtr, nTr, p, yTr, nil, 9, 6, l2, 1e-4, 200, 1e-7)
		return fin, gridCore[0], effectiveSparse[0]
	}
	const kIn = 3
	inFolds := make([]int, nTr)
	for i, fam := range famTr {
		inFolds[i] = foldOfFamily(fam+"::v02in", kIn)
	}
	bestC, bestS := gridCore[0], effectiveSparse[0]
	bestSSE := math.Inf(1)
	for _, lc := range gridCore {
		for _, ls := range effectiveSparse {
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
				m := FitWeightedSIMBlockL2(xTr, len(trI), p, ySub, nil, 9, 3, l2, 1e-4, 200, 1e-5)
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
	fin := FitWeightedSIMBlockL2(Xtr, nTr, p, yTr, nil, 9, 6, l2Fin, 1e-4, 200, 1e-7)
	return fin, bestC, bestS
}

func bootstrapDeltaMM0(ds *BiophysDataset, predA, predB []float64) (float64, float64) {
	if len(predA) != ds.N || len(predB) != ds.N {
		return 0, 0
	}
	famToRows := map[string][]int{}
	var famList []string
	for i, fam := range ds.Families {
		if _, ok := famToRows[fam]; !ok {
			famList = append(famList, fam)
		}
		if ds.MM[i] == 0 {
			famToRows[fam] = append(famToRows[fam], i)
		}
	}
	sort.Strings(famList)
	rng := rand.New(rand.NewSource(42))
	deltas := make([]float64, 1000)
	nf := len(famList)
	for b := 0; b < 1000; b++ {
		var idx []int
		for k := 0; k < nf; k++ {
			idx = append(idx, famToRows[famList[rng.Intn(nf)]]...)
		}
		yt := subsetVec(ds.Y, idx)
		deltas[b] = r2Score(yt, subsetVec(predA, idx)) - r2Score(yt, subsetVec(predB, idx))
	}
	sort.Float64s(deltas)
	return deltas[24], deltas[974]
}

func evalV02ModelCV(ds *BiophysDataset, screen, name string, cols []int, isSparse []bool, gridCore, gridSparse []float64, refM0Pred, refHeroPred []float64) (V02ModelResult, []float64) {
	const nFolds = 10
	folds := make([]int, ds.N)
	for i, fam := range ds.Families {
		folds[i] = foldOfFamily(fam, nFolds)
	}
	pred := make([]float64, ds.N)
	allConv := true
	maxNit := 0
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
			m, _, _ := nestedBlockL2SIMv02(Xtr, famTr, yTr, len(trI), len(cols), isSparse, gridCore, gridSparse)
			pTe, _ := m.Predict(Xte, len(teI), len(cols))
			mu.Lock()
			for k, ri := range teI {
				pred[ri] = pTe[k]
			}
			if !m.Converged {
				allConv = false
			}
			if m.MaxNit > maxNit {
				maxNit = m.MaxNit
			}
			mu.Unlock()
		}(f)
	}
	wg.Wait()

	r2A, rmA, rhA, r20, _, rh0, r21, _, rh1, r22 := stratifiedMetrics(ds, pred)
	var dA, d0, d1, lo0, hi0 float64
	if len(refM0Pred) == ds.N {
		refA, _, _, ref0, _, _, ref1, _, _, _ := stratifiedMetrics(ds, refM0Pred)
		dA, d0, d1 = r2A-refA, r20-ref0, r21-ref1
		lo0, hi0 = bootstrapDeltaMM0(ds, pred, refM0Pred)
	}
	var dh0, lh0, hh0 float64
	if len(refHeroPred) == ds.N {
		_, _, _, h0, _, _, _, _, _, _ := stratifiedMetrics(ds, refHeroPred)
		dh0 = r20 - h0
		lh0, hh0 = bootstrapDeltaMM0(ds, pred, refHeroPred)
	}

	res := V02ModelResult{
		Model: name, Screen: screen, NCols: len(cols),
		AllConverged: allConv, MaxNit: maxNit, MaxIterCap: 200, CapHeadroom3x: maxNit*3 <= 200,
		R2All: r2A, RMSEAll: rmA, SpearmanAll: rhA,
		R2MM0: r20, SpearmanMM0: rh0, R2MM1: r21, SpearmanMM1: rh1, R2MM2: r22,
		DeltaR2All: dA, DeltaR2MM0: d0, DeltaR2MM1: d1,
		DeltaR2MM0CILo: lo0, DeltaR2MM0CIHi: hi0,
		DeltaVsHeroMM0: dh0, DeltaVsHeroCILo: lh0, DeltaVsHeroCIHi: hh0,
	}
	fmt.Printf("[%s] %-22s | cols=%3d | conv=%v maxNit=%2d | all=%.4f | mm0=%.4f (dM0=%.4f [%.4f,%.4f]) | mm1=%.4f | mm2=%.4f\n",
		screen, name, len(cols), allConv, maxNit, r2A, r20, d0, lo0, hi0, r21, r22)
	return res, pred
}

func serializeFullHeroV02(ds *BiophysDataset, screen string, cols []int, colNames []string, isSparse []bool, gridCore, gridSparse []float64) SerializedHeroModel {
	allI := make([]int, ds.N)
	for i := range allI {
		allI[i] = i
	}
	Xsub := subsetColsRows(ds.X, ds.P, allI, cols)
	m, lamC, lamS := nestedBlockL2SIMv02(Xsub, ds.Families, ds.Y, ds.N, len(cols), isSparse, gridCore, gridSparse)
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

func runV02Pipeline(wsDir, procDir string) error {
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

	cM0, spM0, nM0 := buildV02ColsAndGroups(namesAug, "m0")
	cM2, spM2, _ := buildV02ColsAndGroups(namesAug, "m2_fold")
	cM3, spM3, _ := buildV02ColsAndGroups(namesAug, "m3_rloop")
	cM5, spM5, _ := buildV02ColsAndGroups(namesAug, "m5_mm16")
	cHero, spHero, nHero := buildV02ColsAndGroups(namesAug, "hero")
	cCtrl, spCtrl, _ := buildV02ColsAndGroups(namesAug, "hero_plus_ctrl")
	cPhys := buildPhysicsInvariantCols(man.FeatureNames)
	fmt.Printf("v0.2 HierBlockL2 cols: M0=%d | M2=%d | M3=%d | M5=%d | Hero=%d | Hero+Ctrl=%d | PhysInv=%d\n",
		len(cM0), len(cM2), len(cM3), len(cM5), len(cHero), len(cCtrl), len(cPhys))

	gridCore := []float64{1e-3, 1e-2, 1e-1}
	gridSparse := []float64{3e-2, 3e-1, 1.0, 5.0}
	unitCore := []float64{1e-4}
	unitSparse := []float64{1e-4}

	var resAll []V02ModelResult
	oofMap := map[string]map[string][]float64{}
	for _, sc := range []struct {
		name string
		ds   *BiophysDataset
	}{{"target", tDS}, {"donor", dDS}} {
		r0, p0 := evalV02ModelCV(sc.ds, sc.name, "M0_B54_Base", cM0, spM0, unitCore, unitSparse, nil, nil)
		r2, _ := evalV02ModelCV(sc.ds, sc.name, "M2_B54_Fold", cM2, spM2, gridCore, gridSparse, p0, nil)
		r3, _ := evalV02ModelCV(sc.ds, sc.name, "M3_B54_Rloop", cM3, spM3, gridCore, gridSparse, p0, nil)
		r5, _ := evalV02ModelCV(sc.ds, sc.name, "M5_B54_MM16", cM5, spM5, gridCore, gridSparse, p0, nil)
		rh, ph := evalV02ModelCV(sc.ds, sc.name, "M6_HierBlockL2_v02", cHero, spHero, gridCore, gridSparse, p0, nil)
		rc, _ := evalV02ModelCV(sc.ds, sc.name, "M6_HierBlockL2_PlusCtrl", cCtrl, spCtrl, gridCore, gridSparse, p0, ph)
		resAll = append(resAll, r0, r2, r3, r5, rh, rc)
		oofMap[sc.name] = map[string][]float64{"M0": p0, "Hero": ph}
	}

	crossInv := []CrossLoopMetrics{
		evalCrossLoopTransfer(tDS0, dDS0, "Target_DEV", "Donor_DEV", "PhysicsInvariant_57", cPhys, 0.3),
		evalCrossLoopTransfer(dDS0, tDS0, "Donor_DEV", "Target_DEV", "PhysicsInvariant_57", cPhys, 0.3),
	}
	fmt.Println("=== PHYSICS-INVARIANT_57 CROSS-LOOP TRANSFER ===")
	for _, c := range crossInv {
		fmt.Printf("  %s -> %s | rho(all/0/1)=%.4f/%.4f/%.4f | recal_R2(all/0/1)=%.4f/%.4f/%.4f\n",
			c.TrainScreen, c.TestScreen, c.ZeroShotRhoAll, c.ZeroShotRhoMM0, c.ZeroShotRhoMM1,
			c.RecalR2All, c.RecalR2MM0, c.RecalR2MM1)
	}

	heroT := serializeFullHeroV02(tDS, "target", cHero, nHero, spHero, gridCore, gridSparse)
	heroD := serializeFullHeroV02(dDS, "donor", cHero, nHero, spHero, gridCore, gridSparse)
	m0T := serializeFullHeroV02(tDS, "target", cM0, nM0, spM0, unitCore, unitSparse)
	m0D := serializeFullHeroV02(dDS, "donor", cM0, nM0, spM0, unitCore, unitSparse)

	monoT, minSlT := CheckSplineMonotonicity(heroT.Model.Link)
	monoD, minSlD := CheckSplineMonotonicity(heroD.Model.Link)
	fmt.Printf("Full-DEV Spline Monotonicity: target=%.3f (minSlope=%.4f) | donor=%.3f (minSlope=%.4f)\n", monoT, minSlT, monoD, minSlD)
	fmt.Printf("Full-DEV Hero converged: target=%v (maxNit=%d) | donor=%v (maxNit=%d)\n",
		heroT.Model.Converged, heroT.Model.MaxNit, heroD.Model.Converged, heroD.Model.MaxNit)

	writeOOF := func(outName string, ds *BiophysDataset, p0, pHero []float64, heroModel AdditiveSIMModel, heroCols []int) error {
		allI := make([]int, ds.N)
		for i := range allI {
			allI[i] = i
		}
		Xall := subsetColsRows(ds.X, ds.P, allI, heroCols)
		muFull, _ := heroModel.Predict(Xall, ds.N, len(heroCols))
		f, err := os.Create(filepath.Join(wsDir, "results", outName))
		if err != nil {
			return err
		}
		defer f.Close()
		fmt.Fprintln(f, "id\tfamily_id\tmm\ty\toof_M0\toof_Hero_v02\tfullfit_Hero_v02")
		for i := 0; i < ds.N; i++ {
			fmt.Fprintf(f, "%s\t%s\t%d\t%.8f\t%.8f\t%.8f\t%.8f\n", ds.IDs[i], ds.Families[i], ds.MM[i], ds.Y[i], p0[i], pHero[i], muFull[i])
		}
		return nil
	}
	if err := writeOOF("target_dev_v02_oof.tsv", tDS, oofMap["target"]["M0"], oofMap["target"]["Hero"], heroT.Model, cHero); err != nil {
		return err
	}
	if err := writeOOF("donor_dev_v02_oof.tsv", dDS, oofMap["donor"]["M0"], oofMap["donor"]["Hero"], heroD.Model, cHero); err != nil {
		return err
	}

	heroBundle := map[string]any{"target_hero": heroT, "donor_hero": heroD}
	if b, err := json.MarshalIndent(heroBundle, "", "  "); err == nil {
		if err := os.WriteFile(filepath.Join(wsDir, "results", "v02_hero_weights.json"), b, 0644); err != nil {
			return err
		}
	}
	m0Bundle := map[string]any{"target_m0": m0T, "donor_m0": m0D}
	if b, err := json.MarshalIndent(m0Bundle, "", "  "); err == nil {
		if err := os.WriteFile(filepath.Join(wsDir, "results", "v02_m0_weights.json"), b, 0644); err != nil {
			return err
		}
	}

	summary := map[string]any{
		"models":               resAll,
		"cross_loop_invariant": crossInv,
		"full_dev_diagnostics": map[string]any{
			"target_hero_cols":         len(cHero),
			"target_hero_converged":    heroT.Model.Converged,
			"target_hero_max_nit":      heroT.Model.MaxNit,
			"target_spline_frac_nonneg": monoT,
			"target_spline_min_dydx":   minSlT,
			"target_lam_core":          heroT.LamCore,
			"target_lam_sparse":        heroT.LamSparse,
			"donor_hero_cols":          len(cHero),
			"donor_hero_converged":     heroD.Model.Converged,
			"donor_hero_max_nit":       heroD.Model.MaxNit,
			"donor_spline_frac_nonneg": monoD,
			"donor_spline_min_dydx":    minSlD,
			"donor_lam_core":           heroD.LamCore,
			"donor_lam_sparse":         heroD.LamSparse,
		},
		"compute_sec": time.Since(t0).Seconds(),
	}
	if b, err := json.MarshalIndent(summary, "", "  "); err == nil {
		if err := os.WriteFile(filepath.Join(wsDir, "results", "v02_biophys_summary.json"), b, 0644); err != nil {
			return err
		}
	}
	fmt.Printf("DONE run-v02 in %.1fs\n", time.Since(t0).Seconds())
	return nil
}

type FoldEvalPayload struct {
	FoldID       string    `json:"fold_id"`
	Battery      string    `json:"battery"`
	Screen       string    `json:"screen"`
	TrainRows    []int     `json:"train_rows"`
	TestRows     []int     `json:"test_rows"`
	PredM0       []float64 `json:"pred_m0"`
	PredHero     []float64 `json:"pred_hero"`
	PredHeroCtrl []float64 `json:"pred_hero_ctrl"`
	ConvHero     bool      `json:"conv_hero"`
	MaxNitHero   int       `json:"max_nit_hero"`
	LamCoreHero  float64   `json:"lam_core_hero"`
	LamSparseHero float64  `json:"lam_sparse_hero"`
}

func makeBatterySplits(ds *BiophysDataset, screen string, matchedSize int) (batA, batB [][]int) {
	batA = make([][]int, 10)
	for i, fam := range ds.Families {
		f := foldOfFamily(fam, 10)
		batA[f] = append(batA[f], i)
	}
	famToRows := map[string][]int{}
	var fams []string
	for i, fam := range ds.Families {
		if _, ok := famToRows[fam]; !ok {
			fams = append(fams, fam)
		}
		famToRows[fam] = append(famToRows[fam], i)
	}
	sort.Strings(fams)
	batB = make([][]int, 10)
	for k := 0; k < 10; k++ {
		perm := append([]string(nil), fams...)
		rng := rand.New(rand.NewSource(int64(20261213 + k*97 + len(screen))))
		rng.Shuffle(len(perm), func(i, j int) { perm[i], perm[j] = perm[j], perm[i] })
		var te []int
		for _, fam := range perm {
			rows := famToRows[fam]
			if len(te) >= matchedSize {
				break
			}
			te = append(te, rows...)
		}
		sort.Ints(te)
		batB[k] = te
	}
	return batA, batB
}

func runShadowVault(wsDir, procDir string) error {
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

	cM0, spM0, _ := buildV02ColsAndGroups(namesAug, "m0")
	cHero, spHero, _ := buildV02ColsAndGroups(namesAug, "hero")
	cCtrl, spCtrl, _ := buildV02ColsAndGroups(namesAug, "hero_plus_ctrl")
	cPhys := buildPhysicsInvariantCols(man.FeatureNames)

	gridCore := []float64{1e-3, 1e-2, 1e-1}
	gridSparse := []float64{3e-2, 3e-1, 1.0, 5.0}

	evalSplitList := func(ds *BiophysDataset, screen string, batName string, teLists [][]int) []FoldEvalPayload {
		out := make([]FoldEvalPayload, len(teLists))
		l2M0 := makeL2Vec(spM0, 1e-4, 1e-4)

		var wg sync.WaitGroup
		sem := make(chan struct{}, 6)
		for k, teRows := range teLists {
			wg.Add(1)
			go func(idx int, te []int) {
				defer wg.Done()
				sem <- struct{}{}
				defer func() { <-sem }()
				inTest := make([]bool, ds.N)
				for _, r := range te {
					inTest[r] = true
				}
				var tr []int
				var famTr []string
				for i := 0; i < ds.N; i++ {
					if !inTest[i] {
						tr = append(tr, i)
						famTr = append(famTr, ds.Families[i])
					}
				}
				yTr := subsetVec(ds.Y, tr)
				Xtr0 := subsetColsRows(ds.X, ds.P, tr, cM0)
				Xte0 := subsetColsRows(ds.X, ds.P, te, cM0)
				m0 := FitWeightedSIMBlockL2(Xtr0, len(tr), len(cM0), yTr, nil, 9, 6, l2M0, 1e-4, 200, 1e-7)
				p0, _ := m0.Predict(Xte0, len(te), len(cM0))

				XtrH := subsetColsRows(ds.X, ds.P, tr, cHero)
				XteH := subsetColsRows(ds.X, ds.P, te, cHero)
				mh, lc, ls := nestedBlockL2SIMv02(XtrH, famTr, yTr, len(tr), len(cHero), spHero, gridCore, gridSparse)
				ph, _ := mh.Predict(XteH, len(te), len(cHero))

				// PlusCtrl reuses the fold-internal nested (lc, ls) selected strictly on tr
				l2Ctrl := makeL2Vec(spCtrl, lc, ls)
				XtrC := subsetColsRows(ds.X, ds.P, tr, cCtrl)
				XteC := subsetColsRows(ds.X, ds.P, te, cCtrl)
				mc := FitWeightedSIMBlockL2(XtrC, len(tr), len(cCtrl), yTr, nil, 9, 6, l2Ctrl, 1e-4, 200, 1e-7)
				pc, _ := mc.Predict(XteC, len(te), len(cCtrl))

				out[idx] = FoldEvalPayload{
					FoldID: fmt.Sprintf("%s_%s_%02d", screen, batName, idx), Battery: batName, Screen: screen,
					TrainRows: tr, TestRows: te,
					PredM0: p0, PredHero: ph, PredHeroCtrl: pc,
					ConvHero: mh.Converged, MaxNitHero: mh.MaxNit,
					LamCoreHero: lc, LamSparseHero: ls,
				}
			}(k, teRows)
		}
		wg.Wait()
		return out
	}

	tBatA, tBatB := makeBatterySplits(tDS, "target", 4190)
	dBatA, dBatB := makeBatterySplits(dDS, "donor", 4117)

	payloads := append(evalSplitList(tDS, "target", "A_disjoint10", tBatA), evalSplitList(tDS, "target", "B_matchedN10", tBatB)...)
	payloads = append(payloads, evalSplitList(dDS, "donor", "A_disjoint10", dBatA)...)
	payloads = append(payloads, evalSplitList(dDS, "donor", "B_matchedN10", dBatB)...)

	allT := make([]int, tDS0.N)
	for i := range allT {
		allT[i] = i
	}
	allD := make([]int, dDS0.N)
	for i := range allD {
		allD[i] = i
	}
	mPhysT := FitAdditiveSIM(subsetColsRows(tDS0.X, tDS0.P, allT, cPhys), tDS0.N, len(cPhys), tDS0.Y, 9, 8, 0.3, 1e-4)
	mPhysD := FitAdditiveSIM(subsetColsRows(dDS0.X, dDS0.P, allD, cPhys), dDS0.N, len(cPhys), dDS0.Y, 9, 8, 0.3, 1e-4)
	_, etaTtoD := mPhysT.Predict(subsetColsRows(dDS0.X, dDS0.P, allD, cPhys), dDS0.N, len(cPhys))
	_, etaDtoT := mPhysD.Predict(subsetColsRows(tDS0.X, tDS0.P, allT, cPhys), tDS0.N, len(cPhys))

	crossFoldMetrics := func(ds *BiophysDataset, eta []float64, batName string, teLists [][]int, dir string) []map[string]any {
		var out []map[string]any
		for k, te := range teLists {
			inTe := make([]bool, ds.N)
			for _, r := range te {
				inTe[r] = true
			}
			var trE, trY, teE, teY []float64
			for i := 0; i < ds.N; i++ {
				if inTe[i] {
					teE = append(teE, eta[i])
					teY = append(teY, ds.Y[i])
				} else {
					trE = append(trE, eta[i])
					trY = append(trY, ds.Y[i])
				}
			}
			lk, em, es, ym, ys := Fit1DSplineRecalibration(trE, trY, 9, 1e-4)
			p := Eval1DSplineRecalibration(teE, lk, em, es, ym, ys)
			out = append(out, map[string]any{
				"fold_id": fmt.Sprintf("%s_%s_%02d", dir, batName, k),
				"battery": batName, "direction": dir, "n_test": len(te),
				"zero_shot_rho": spearmanR(teY, teE),
				"recal_r2":      r2Score(teY, p),
			})
		}
		return out
	}
	var crossE6 []map[string]any
	crossE6 = append(crossE6, crossFoldMetrics(dDS0, etaTtoD, "A_disjoint10", dBatA, "Target_to_Donor")...)
	crossE6 = append(crossE6, crossFoldMetrics(dDS0, etaTtoD, "B_matchedN10", dBatB, "Target_to_Donor")...)
	crossE6 = append(crossE6, crossFoldMetrics(tDS0, etaDtoT, "A_disjoint10", tBatA, "Donor_to_Target")...)
	crossE6 = append(crossE6, crossFoldMetrics(tDS0, etaDtoT, "B_matchedN10", tBatB, "Donor_to_Target")...)

	out := map[string]any{
		"folds":       payloads,
		"cross_e6":    crossE6,
		"compute_sec": time.Since(t0).Seconds(),
	}
	b, err := json.Marshal(out)
	if err != nil {
		return err
	}
	outPath := filepath.Join(procDir, "shadow_vault_go_folds.json")
	if err := os.WriteFile(outPath, b, 0644); err != nil {
		return err
	}
	fmt.Printf("DONE shadow-vault Go fits (%d folds) -> %s in %.1fs\n", len(payloads), outPath, time.Since(t0).Seconds())
	return nil
}

func runCheckThreads(wsDir, procDir, outJSON string) error {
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
	cHero, spHero, _ := buildV02ColsAndGroups(namesAug, "hero")
	l2 := makeL2Vec(spHero, 0.01, 0.3)

	fitFull := func(ds *BiophysDataset) (AdditiveSIMModel, []float64) {
		allI := make([]int, ds.N)
		for i := range allI {
			allI[i] = i
		}
		Xall := subsetColsRows(ds.X, ds.P, allI, cHero)
		m := FitWeightedSIMBlockL2(Xall, ds.N, len(cHero), ds.Y, nil, 9, 6, l2, 1e-4, 200, 1e-7)
		p, _ := m.Predict(Xall, ds.N, len(cHero))
		return m, p
	}
	mT, pT := fitFull(tDS)
	mD, pD := fitFull(dDS)
	payload := map[string]any{
		"target_b":    mT.B,
		"target_pred": pT[:100],
		"target_nit":  mT.MaxNit,
		"target_conv": mT.Converged,
		"donor_b":     mD.B,
		"donor_pred":  pD[:100],
		"donor_nit":   mD.MaxNit,
		"donor_conv":  mD.Converged,
	}
	b, _ := json.Marshal(payload)
	return os.WriteFile(outJSON, b, 0644)
}

func runM5Repair(wsDir, procDir string) error {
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
	cM0, spM0, _ := buildV02ColsAndGroups(namesAug, "m0")
	cM5, spM5, _ := buildV02ColsAndGroups(namesAug, "m5_mm16")
	gridCore := []float64{1e-3, 1e-2, 1e-1}
	gridSparse := []float64{3e-2, 3e-1, 1.0, 5.0}
	unitC, unitS := []float64{1e-4}, []float64{1e-4}

	_, p0T := evalV02ModelCV(tDS, "target", "M0_B54_Base", cM0, spM0, unitC, unitS, nil, nil)
	r5T, _ := evalV02ModelCV(tDS, "target", "M5_B54_MM16", cM5, spM5, gridCore, gridSparse, p0T, nil)
	_, p0D := evalV02ModelCV(dDS, "donor", "M0_B54_Base", cM0, spM0, unitC, unitS, nil, nil)
	r5D, _ := evalV02ModelCV(dDS, "donor", "M5_B54_MM16", cM5, spM5, gridCore, gridSparse, p0D, nil)

	sumPath := filepath.Join(wsDir, "results", "v02_biophys_summary.json")
	rawSum, err := os.ReadFile(sumPath)
	if err != nil {
		return err
	}
	var sumObj struct {
		Models             []V02ModelResult   `json:"models"`
		CrossLoopInvariant []CrossLoopMetrics `json:"cross_loop_invariant"`
		FullDevDiagnostics map[string]any     `json:"full_dev_diagnostics"`
		ComputeSec         float64            `json:"compute_sec"`
	}
	if err := json.Unmarshal(rawSum, &sumObj); err != nil {
		return err
	}
	for i := range sumObj.Models {
		if sumObj.Models[i].Model == "M5_B54_MM16" {
			if sumObj.Models[i].Screen == "target" {
				sumObj.Models[i] = r5T
			} else if sumObj.Models[i].Screen == "donor" {
				sumObj.Models[i] = r5D
			}
		} else {
			sumObj.Models[i].MaxIterCap = 200
			sumObj.Models[i].CapHeadroom3x = sumObj.Models[i].MaxNit*3 <= 200
		}
	}
	outBytes, err := json.MarshalIndent(sumObj, "", "  ")
	if err != nil {
		return err
	}
	return os.WriteFile(sumPath, outBytes, 0644)
}

type RecalibrationSpline struct {
	Direction string     `json:"direction"`
	Link      SplineLink `json:"link"`
	EtaMean   float64    `json:"eta_mean"`
	EtaStd    float64    `json:"eta_std"`
	YMean     float64    `json:"y_mean"`
	YStd      float64    `json:"y_std"`
}

func serializeFullAdditiveSIM(ds *BiophysDataset, screen string, cols []int, colNames []string, l2Val float64) SerializedHeroModel {
	allI := make([]int, ds.N)
	for i := range allI {
		allI[i] = i
	}
	Xsub := subsetColsRows(ds.X, ds.P, allI, cols)
	m := FitAdditiveSIM(Xsub, ds.N, len(cols), ds.Y, 9, 6, l2Val, 1e-4)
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
		Model: m, TopWeights: ws, LamCore: l2Val, LamSparse: l2Val,
	}
}

func runExportV03ModelsAndLobo(wsDir, procDir string) error {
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

	cM0, spM0, nM0 := buildV02ColsAndGroups(namesAug, "m0")
	cHero, spHero, nHero := buildV02ColsAndGroups(namesAug, "hero")
	cNoNonlin, spNoNonlin, _ := buildV02ColsAndGroups(namesAug, "hero_no_nonlin")
	cCtrl, spCtrl, nCtrl := buildV02ColsAndGroups(namesAug, "hero_plus_ctrl")
	cPhys := buildPhysicsInvariantCols(man.FeatureNames)
	nPhys := make([]string, len(cPhys))
	for i, c := range cPhys {
		nPhys[i] = man.FeatureNames[c]
	}

	gridCore := []float64{1e-3, 1e-2, 1e-1}
	gridSparse := []float64{3e-2, 3e-1, 1.0, 5.0}
	unitCore := []float64{1e-4}
	unitSparse := []float64{1e-4}

	// 1. Export all frozen full-DEV models (Hero, M0, PlusCtrl, Phys57 + DEV-fitted recalibration splines)
	heroT := serializeFullHeroV02(tDS, "target", cHero, nHero, spHero, gridCore, gridSparse)
	heroD := serializeFullHeroV02(dDS, "donor", cHero, nHero, spHero, gridCore, gridSparse)
	m0T := serializeFullHeroV02(tDS, "target", cM0, nM0, spM0, unitCore, unitSparse)
	m0D := serializeFullHeroV02(dDS, "donor", cM0, nM0, spM0, unitCore, unitSparse)
	ctrlT := serializeFullHeroV02(tDS, "target", cCtrl, nCtrl, spCtrl, gridCore, gridSparse)
	ctrlD := serializeFullHeroV02(dDS, "donor", cCtrl, nCtrl, spCtrl, gridCore, gridSparse)

	physT := serializeFullAdditiveSIM(tDS0, "target", cPhys, nPhys, 0.3)
	physD := serializeFullAdditiveSIM(dDS0, "donor", cPhys, nPhys, 0.3)

	allT := make([]int, tDS0.N)
	for i := range allT {
		allT[i] = i
	}
	allD := make([]int, dDS0.N)
	for i := range allD {
		allD[i] = i
	}
	_, etaTtoD_dev := physT.Model.Predict(subsetColsRows(dDS0.X, dDS0.P, allD, cPhys), dDS0.N, len(cPhys))
	lkT2D, emT2D, esT2D, ymT2D, ysT2D := Fit1DSplineRecalibration(etaTtoD_dev, dDS0.Y, 9, 1e-4)
	recalT2D := RecalibrationSpline{
		Direction: "Target_to_Donor", Link: lkT2D,
		EtaMean: emT2D, EtaStd: esT2D, YMean: ymT2D, YStd: ysT2D,
	}

	_, etaDtoT_dev := physD.Model.Predict(subsetColsRows(tDS0.X, tDS0.P, allT, cPhys), tDS0.N, len(cPhys))
	lkD2T, emD2T, esD2T, ymD2T, ysD2T := Fit1DSplineRecalibration(etaDtoT_dev, tDS0.Y, 9, 1e-4)
	recalD2T := RecalibrationSpline{
		Direction: "Donor_to_Target", Link: lkD2T,
		EtaMean: emD2T, EtaStd: esD2T, YMean: ymD2T, YStd: ysD2T,
	}

	frozenBundle := map[string]any{
		"target_hero":      heroT,
		"donor_hero":       heroD,
		"target_m0":        m0T,
		"donor_m0":         m0D,
		"target_plus_ctrl": ctrlT,
		"donor_plus_ctrl":  ctrlD,
		"target_phys57":    physT,
		"donor_phys57":     physD,
		"recal_t2d_spline": recalT2D,
		"recal_d2t_spline": recalD2T,
		"names_aug":        namesAug,
		"compute_sec":      time.Since(t0).Seconds(),
	}
	fbBytes, err := json.MarshalIndent(frozenBundle, "", "  ")
	if err != nil {
		return err
	}
	if err := os.WriteFile(filepath.Join(wsDir, "results", "v03_go_frozen_models.json"), fbBytes, 0644); err != nil {
		return err
	}
	// Also keep v02_hero_weights.json in sync identically (deterministic fit on same DEV data)
	fmt.Printf("Exported v03_go_frozen_models.json (Target/Donor Hero+M0+PlusCtrl+Phys57+RecalSplines) in %.1fs\n", time.Since(t0).Seconds())

	// 2. Claim 3 Exact Leave-One-Block-Out (LOBO) comparison: Hero (299) vs M6_NoNonlin (294)
	rHT, pHT := evalV02ModelCV(tDS, "target", "M6_HierBlockL2_v02", cHero, spHero, gridCore, gridSparse, nil, nil)
	rNT, pNT := evalV02ModelCV(tDS, "target", "M6_NoNonlin_294", cNoNonlin, spNoNonlin, gridCore, gridSparse, nil, pHT)
	rHD, pHD := evalV02ModelCV(dDS, "donor", "M6_HierBlockL2_v02", cHero, spHero, gridCore, gridSparse, nil, nil)
	rND, pND := evalV02ModelCV(dDS, "donor", "M6_NoNonlin_294", cNoNonlin, spNoNonlin, gridCore, gridSparse, nil, pHD)

	bootDeltaSubset := func(ds *BiophysDataset, pFull, pSub []float64, mmFilter int) map[string]float64 {
		famRows := map[string][]int{}
		var fams []string
		var allRows []int
		for i, fam := range ds.Families {
			if mmFilter >= 0 && ds.MM[i] != mmFilter {
				continue
			}
			if _, ok := famRows[fam]; !ok {
				fams = append(fams, fam)
			}
			famRows[fam] = append(famRows[fam], i)
			allRows = append(allRows, i)
		}
		sort.Strings(fams)
		pt := r2Score(subsetVec(ds.Y, allRows), subsetVec(pFull, allRows)) - r2Score(subsetVec(ds.Y, allRows), subsetVec(pSub, allRows))
		rng := rand.New(rand.NewSource(42))
		deltas := make([]float64, 1000)
		nf := len(fams)
		for b := 0; b < 1000; b++ {
			var idx []int
			for k := 0; k < nf; k++ {
				idx = append(idx, famRows[fams[rng.Intn(nf)]]...)
			}
			yt := subsetVec(ds.Y, idx)
			deltas[b] = r2Score(yt, subsetVec(pFull, idx)) - r2Score(yt, subsetVec(pSub, idx))
		}
		sort.Float64s(deltas)
		return map[string]float64{"delta_r2_nonlin": pt, "ci95_lo": deltas[24], "ci95_hi": deltas[974]}
	}

	loboOut := map[string]any{
		"target": map[string]any{
			"hero_299":         rHT,
			"no_nonlin_294":    rNT,
			"lobo_delta_all":   bootDeltaSubset(tDS, pHT, pNT, -1),
			"lobo_delta_mm0":   bootDeltaSubset(tDS, pHT, pNT, 0),
			"lobo_delta_mm1":   bootDeltaSubset(tDS, pHT, pNT, 1),
		},
		"donor": map[string]any{
			"hero_299":         rHD,
			"no_nonlin_294":    rND,
			"lobo_delta_all":   bootDeltaSubset(dDS, pHD, pND, -1),
			"lobo_delta_mm0":   bootDeltaSubset(dDS, pHD, pND, 0),
			"lobo_delta_mm1":   bootDeltaSubset(dDS, pHD, pND, 1),
		},
		"dropped_5_nonlin_cols": []string{"hinge_dg_open_5", "hinge_dg_open_8", "inter_dg_open_x_rnadna", "quad_dg_open_sq", "quad_rnadna_sq"},
		"compute_sec":           time.Since(t0).Seconds(),
	}
	lbBytes, err := json.MarshalIndent(loboOut, "", "  ")
	if err != nil {
		return err
	}
	return os.WriteFile(filepath.Join(wsDir, "results", "v03_lobo_nonlin.json"), lbBytes, 0644)
}
