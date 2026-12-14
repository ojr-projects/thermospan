package main

import (
	"math"
	"sort"
)

type SplineLink struct {
	Knots    []float64 `json:"knots"`
	GRaw     []float64 `json:"g_raw"`
	ColScale []float64 `json:"col_scale"`
}

type AdditiveSIMModel struct {
	ColMean   []float64  `json:"col_mean"`
	ColStd    []float64  `json:"col_std"`
	YMean     float64    `json:"y_mean"`
	YStd      float64    `json:"y_std"`
	B         []float64  `json:"b"`
	EtaMean   float64    `json:"eta_mean"`
	EtaStd    float64    `json:"eta_std"`
	Link      SplineLink `json:"link"`
	L2Reg     float64    `json:"l2_reg"`
	Converged bool       `json:"converged"`
	MaxNit    int        `json:"max_nit"`
}

func quantileKnots(eta []float64, nKnots int) []float64 {
	sorted := make([]float64, len(eta))
	copy(sorted, eta)
	sort.Float64s(sorted)
	knots := make([]float64, 0, nKnots)
	prev := math.NaN()
	for k := 0; k < nKnots; k++ {
		q := 0.02 + 0.96*float64(k)/float64(max(nKnots-1, 1))
		pos := q * float64(len(sorted)-1)
		lo := int(math.Floor(pos))
		hi := int(math.Ceil(pos))
		frac := pos - float64(lo)
		val := sorted[lo]*(1.0-frac) + sorted[hi]*frac
		if math.IsNaN(prev) || math.Abs(val-prev) > 1e-10 {
			knots = append(knots, val)
			prev = val
		}
	}
	return knots
}

func splineBasisAndDeriv(eta []float64, knots []float64) (B []float64, dB []float64, m int) {
	n := len(eta)
	m = 4 + len(knots)
	B = make([]float64, n*m)
	dB = make([]float64, n*m)
	hasBounds := len(knots) >= 2
	var lo, hi float64
	if hasBounds {
		lo = knots[0] - 0.15
		hi = knots[len(knots)-1] + 0.15
	}
	evalOne := func(e float64, rowB, rowD []float64) {
		e2 := e * e
		e3 := e2 * e
		rowB[0] = 1.0
		rowB[1] = e
		rowB[2] = e2
		rowB[3] = e3
		rowD[0] = 0.0
		rowD[1] = 1.0
		rowD[2] = 2.0 * e
		rowD[3] = 3.0 * e2
		for k, kn := range knots {
			d := e - kn
			if d > 0 {
				d2 := d * d
				rowB[4+k] = d2 * d
				rowD[4+k] = 3.0 * d2
			}
		}
	}
	for i, e := range eta {
		rowB := B[i*m : (i+1)*m]
		rowD := dB[i*m : (i+1)*m]
		if hasBounds && e < lo {
			evalOne(lo, rowB, rowD)
			delta := e - lo
			for j := 0; j < m; j++ {
				rowB[j] += rowD[j] * delta
			}
		} else if hasBounds && e > hi {
			evalOne(hi, rowB, rowD)
			delta := e - hi
			for j := 0; j < m; j++ {
				rowB[j] += rowD[j] * delta
			}
		} else {
			evalOne(e, rowB, rowD)
		}
	}
	return B, dB, m
}

func splineBasisDeriv2(eta []float64, knots []float64) (B, dB, ddB []float64, m int) {
	n := len(eta)
	m = 4 + len(knots)
	B = make([]float64, n*m)
	dB = make([]float64, n*m)
	ddB = make([]float64, n*m)
	hasBounds := len(knots) >= 2
	var lo, hi float64
	if hasBounds {
		lo = knots[0] - 0.15
		hi = knots[len(knots)-1] + 0.15
	}
	evalOne := func(e float64, rowB, rowD, rowDD []float64) {
		e2 := e * e
		e3 := e2 * e
		rowB[0] = 1.0
		rowB[1] = e
		rowB[2] = e2
		rowB[3] = e3
		rowD[0] = 0.0
		rowD[1] = 1.0
		rowD[2] = 2.0 * e
		rowD[3] = 3.0 * e2
		rowDD[0] = 0.0
		rowDD[1] = 0.0
		rowDD[2] = 2.0
		rowDD[3] = 6.0 * e
		for k, kn := range knots {
			d := e - kn
			if d > 0 {
				d2 := d * d
				rowB[4+k] = d2 * d
				rowD[4+k] = 3.0 * d2
				rowDD[4+k] = 6.0 * d
			}
		}
	}
	for i, e := range eta {
		rowB := B[i*m : (i+1)*m]
		rowD := dB[i*m : (i+1)*m]
		rowDD := ddB[i*m : (i+1)*m]
		if hasBounds && e < lo {
			evalOne(lo, rowB, rowD, rowDD)
			delta := e - lo
			for j := 0; j < m; j++ {
				rowB[j] += rowD[j] * delta
				rowDD[j] = 0.0 // linear extrapolation has zero second derivative
			}
		} else if hasBounds && e > hi {
			evalOne(hi, rowB, rowD, rowDD)
			delta := e - hi
			for j := 0; j < m; j++ {
				rowB[j] += rowD[j] * delta
				rowDD[j] = 0.0
			}
		} else {
			evalOne(e, rowB, rowD, rowDD)
		}
	}
	return B, dB, ddB, m
}

func fitSplineLinkContinuous(eta []float64, yWork []float64, nKnots int, spReg float64) (SplineLink, []float64) {
	n := len(eta)
	knots := quantileKnots(eta, nKnots)
	B, _, m := splineBasisAndDeriv(eta, knots)
	colScale := make([]float64, m)
	colScale[0] = 1.0
	col := make([]float64, n)
	for j := 1; j < m; j++ {
		for i := 0; i < n; i++ {
			col[i] = B[i*m+j]
		}
		_, s := meanStd(col)
		if s < 1e-6 {
			s = 1e-6
		}
		colScale[j] = s
	}
	Bstd := make([]float64, n*m)
	for i := 0; i < n; i++ {
		for j := 0; j < m; j++ {
			Bstd[i*m+j] = B[i*m+j] / colScale[j]
		}
	}
	gram := matTMat(Bstd, n, m)
	nf := float64(n)
	for i := range gram {
		gram[i] /= nf
	}
	for j := 1; j < m; j++ {
		gram[j*m+j] += spReg
	}
	gram[0] += 1e-12
	rhs := matTVec(Bstd, n, m, yWork)
	for j := range rhs {
		rhs[j] /= nf
	}
	gS, err := solveSymRidge(gram, rhs, m)
	if err != nil {
		for j := 1; j < m; j++ {
			gram[j*m+j] += 1e-3
		}
		gS, _ = solveSymRidge(gram, rhs, m)
	}
	gRaw := make([]float64, m)
	for j := 0; j < m; j++ {
		gRaw[j] = gS[j] / colScale[j]
	}
	mu := matVec(B, n, m, gRaw)
	return SplineLink{Knots: knots, GRaw: gRaw, ColScale: colScale}, mu
}

func standardizeMatrix(X []float64, n, p int) (Xs []float64, colMean []float64, colStd []float64) {
	Xs = make([]float64, n*p)
	colMean = make([]float64, p)
	colStd = make([]float64, p)
	for j := 0; j < p; j++ {
		s := 0.0
		for i := 0; i < n; i++ {
			s += X[i*p+j]
		}
		m := s / float64(n)
		colMean[j] = m
		ss := 0.0
		for i := 0; i < n; i++ {
			d := X[i*p+j] - m
			ss += d * d
		}
		sd := math.Sqrt(ss / float64(n))
		if sd < 1e-6 {
			sd = 1e-6
		}
		colStd[j] = sd
		inv := 1.0 / sd
		for i := 0; i < n; i++ {
			Xs[i*p+j] = (X[i*p+j] - m) * inv
		}
	}
	return Xs, colMean, colStd
}

func applyStandardize(X []float64, n, p int, colMean, colStd []float64) []float64 {
	Xs := make([]float64, n*p)
	for i := 0; i < n; i++ {
		rowIn := X[i*p : (i+1)*p]
		rowOut := Xs[i*p : (i+1)*p]
		for j := 0; j < p; j++ {
			rowOut[j] = (rowIn[j] - colMean[j]) / colStd[j]
		}
	}
	return Xs
}

func FitAdditiveSIM(X []float64, n, p int, y []float64, nKnots, nRounds int, l2Reg, spReg float64) AdditiveSIMModel {
	l2PerCol := make([]float64, p)
	for j := 0; j < p; j++ {
		l2PerCol[j] = l2Reg
	}
	return FitWeightedSIMBlockL2(X, n, p, y, nil, nKnots, nRounds, l2PerCol, spReg, 600, 1e-6)
}

func (m *AdditiveSIMModel) Predict(X []float64, n, p int) (mu []float64, etaN []float64) {
	Xs := applyStandardize(X, n, p, m.ColMean, m.ColStd)
	etaRaw := matVec(Xs, n, p, m.B)
	etaN = make([]float64, n)
	for i := 0; i < n; i++ {
		etaN[i] = (etaRaw[i] - m.EtaMean) / m.EtaStd
	}
	B, _, k := splineBasisAndDeriv(etaN, m.Link.Knots)
	muWork := matVec(B, n, k, m.Link.GRaw)
	mu = make([]float64, n)
	for i := 0; i < n; i++ {
		mu[i] = m.YMean + m.YStd*muWork[i]
	}
	return mu, etaN
}

// Fit1DSplineRecalibration fits a 1D monotone/smooth cubic-spline recalibration g(eta)
// from a latent index prediction onto a target assay scale (for cross-loop transfer).
func Fit1DSplineRecalibration(etaTrain, yTrain []float64, nKnots int, spReg float64) (SplineLink, float64, float64, float64, float64) {
	yMean, yStd := meanStd(yTrain)
	em, es := meanStd(etaTrain)
	if es < 1e-6 {
		es = 1.0
	}
	etaN := make([]float64, len(etaTrain))
	yW := make([]float64, len(yTrain))
	for i := range etaTrain {
		etaN[i] = (etaTrain[i] - em) / es
		yW[i] = (yTrain[i] - yMean) / yStd
	}
	link, _ := fitSplineLinkContinuous(etaN, yW, nKnots, spReg)
	return link, em, es, yMean, yStd
}

func Eval1DSplineRecalibration(eta []float64, link SplineLink, em, es, yMean, yStd float64) []float64 {
	etaN := make([]float64, len(eta))
	for i, e := range eta {
		etaN[i] = (e - em) / es
	}
	B, _, k := splineBasisAndDeriv(etaN, link.Knots)
	muW := matVec(B, len(eta), k, link.GRaw)
	mu := make([]float64, len(eta))
	for i, v := range muW {
		mu[i] = yMean + yStd*v
	}
	return mu
}

// FitAdditiveSIMBlockL2 fits y ~ g(b0 + X*b) with per-column L2 penalty l2PerCol.
func FitAdditiveSIMBlockL2(X []float64, n, p int, y []float64, nKnots, nRounds int, l2PerCol []float64, spReg float64) AdditiveSIMModel {
	return FitWeightedSIMBlockL2(X, n, p, y, nil, nKnots, nRounds, l2PerCol, spReg, 180, 1e-7)
}

func FitAdditiveSIMBlockL2Opts(X []float64, n, p int, y []float64, nKnots, nRounds int, l2PerCol []float64, spReg float64, maxIter int, gtol float64) AdditiveSIMModel {
	return FitWeightedSIMBlockL2(X, n, p, y, nil, nKnots, nRounds, l2PerCol, spReg, maxIter, gtol)
}

func fitSplineLinkWeighted(eta []float64, yWork []float64, weights []float64, nKnots int, spReg float64) (SplineLink, []float64) {
	if weights == nil {
		return fitSplineLinkContinuous(eta, yWork, nKnots, spReg)
	}
	n := len(eta)
	knots := quantileKnots(eta, nKnots)
	B, _, m := splineBasisAndDeriv(eta, knots)
	colScale := make([]float64, m)
	colScale[0] = 1.0
	col := make([]float64, n)
	for j := 1; j < m; j++ {
		for i := 0; i < n; i++ {
			col[i] = B[i*m+j]
		}
		_, s := meanStd(col)
		if s < 1e-6 {
			s = 1e-6
		}
		colScale[j] = s
	}
	Bstd := make([]float64, n*m)
	wHalf := make([]float64, n)
	for i := 0; i < n; i++ {
		wi := weights[i]
		if wi < 0 {
			wi = 0
		}
		wHalf[i] = math.Sqrt(wi)
		for j := 0; j < m; j++ {
			Bstd[i*m+j] = (B[i*m+j] / colScale[j]) * wHalf[i]
		}
	}
	yw := make([]float64, n)
	for i := 0; i < n; i++ {
		yw[i] = yWork[i] * wHalf[i]
	}
	gram := matTMat(Bstd, n, m)
	nf := float64(n)
	for i := range gram {
		gram[i] /= nf
	}
	for j := 1; j < m; j++ {
		gram[j*m+j] += spReg
	}
	gram[0] += 1e-12
	rhs := matTVec(Bstd, n, m, yw)
	for j := range rhs {
		rhs[j] /= nf
	}
	gS, err := solveSymRidge(gram, rhs, m)
	if err != nil {
		for j := 1; j < m; j++ {
			gram[j*m+j] += 1e-3
		}
		gS, _ = solveSymRidge(gram, rhs, m)
	}
	gRaw := make([]float64, m)
	for j := 0; j < m; j++ {
		gRaw[j] = gS[j] / colScale[j]
	}
	mu := matVec(B, n, m, gRaw)
	return SplineLink{Knots: knots, GRaw: gRaw, ColScale: colScale}, mu
}

// CheckSplineMonotonicity checks the fraction of grid points in [knots[0], knots[last]]
// with non-negative derivative dy/deta > -1e-4, plus the minimum derivative.
func CheckSplineMonotonicity(link SplineLink) (fracNonNeg float64, minSlope float64) {
	if len(link.Knots) < 2 {
		return 1.0, 0
	}
	lo := link.Knots[0]
	hi := link.Knots[len(link.Knots)-1]
	const gridN = 101
	grid := make([]float64, gridN)
	for i := 0; i < gridN; i++ {
		grid[i] = lo + (hi-lo)*float64(i)/float64(gridN-1)
	}
	_, dB, m := splineBasisAndDeriv(grid, link.Knots)
	dMu := matVec(dB, gridN, m, link.GRaw)
	minSlope = math.Inf(1)
	nonNeg := 0
	for _, v := range dMu {
		if v < minSlope {
			minSlope = v
		}
		if v > -1e-4 {
			nonNeg++
		}
	}
	return float64(nonNeg) / float64(gridN), minSlope
}

// FitWeightedSIMBlockL2 fits y ~ g(b0 + X*b) with optional sample weights and per-column L2 penalty.
func FitWeightedSIMBlockL2(X []float64, n, p int, y []float64, weights []float64, nKnots, nRounds int, l2PerCol []float64, spReg float64, maxIter int, gtol float64) AdditiveSIMModel {
	yMean, yStd := meanStd(y)
	if yStd <= 1e-30 {
		return AdditiveSIMModel{
			ColMean: make([]float64, p), ColStd: make([]float64, p),
			YMean: yMean, YStd: 1.0, B: make([]float64, p), Converged: true,
		}
	}
	yWork := make([]float64, n)
	for i := 0; i < n; i++ {
		yWork[i] = (y[i] - yMean) / yStd
	}
	Xs, colMean, colStd := standardizeMatrix(X, n, p)

	var wNorm []float64
	if weights != nil {
		wNorm = make([]float64, n)
		wSum := 0.0
		for i := 0; i < n; i++ {
			if weights[i] > 0 {
				wNorm[i] = weights[i]
				wSum += weights[i]
			}
		}
		if wSum > 1e-12 {
			sc := float64(n) / wSum
			for i := 0; i < n; i++ {
				wNorm[i] *= sc
			}
		} else {
			wNorm = nil
		}
	}

	nf := float64(n)
	gram := matTMat(Xs, n, p)
	for i := range gram {
		gram[i] /= nf
	}
	for j := 0; j < p; j++ {
		gram[j*p+j] += l2PerCol[j] + 1e-6
	}
	rhs := matTVec(Xs, n, p, yWork)
	for j := range rhs {
		rhs[j] /= nf
	}
	bInit, err := solveSymRidge(gram, rhs, p)
	if err != nil {
		bInit = make([]float64, p)
		for j := 0; j < p; j++ {
			bInit[j] = 1.0 / math.Sqrt(float64(p))
		}
	}
	bn := norm2(bInit)
	b := make([]float64, p)
	if bn > 1e-8 {
		for j := 0; j < p; j++ {
			b[j] = bInit[j] / bn
		}
	} else {
		for j := 0; j < p; j++ {
			b[j] = 1.0 / math.Sqrt(float64(p))
		}
	}

	maxNit := 0
	allConv := true
	wRes := make([]float64, n)
	hVec := make([]float64, n)
	negGrad := make([]float64, p)
	bvNew := make([]float64, p)
	stepDiff := make([]float64, p)

	evalState := func(bv []float64, link SplineLink) (loss float64, grad []float64, mu, dmu, ddmu, res []float64) {
		ev := matVec(Xs, n, p, bv)
		B, dB, ddB, m := splineBasisDeriv2(ev, link.Knots)
		mu = matVec(B, n, m, link.GRaw)
		dmu = matVec(dB, n, m, link.GRaw)
		ddmu = matVec(ddB, n, m, link.GRaw)
		res = make([]float64, n)
		loss = 0.0
		for i := 0; i < n; i++ {
			wi := 1.0
			if wNorm != nil {
				wi = wNorm[i]
			}
			r := mu[i] - yWork[i]
			res[i] = r
			loss += wi * r * r
			wRes[i] = (wi * r * dmu[i]) / nf
		}
		reg := 0.0
		for j := 0; j < p; j++ {
			reg += l2PerCol[j] * bv[j] * bv[j]
		}
		loss = 0.5*loss/nf + 0.5*reg
		grad = matTVec(Xs, n, p, wRes)
		for j := 0; j < p; j++ {
			grad[j] += l2PerCol[j] * bv[j]
		}
		return loss, grad, mu, dmu, ddmu, res
	}

	gnVec := make([]float64, n)
	gnSched := []float64{0.0, 1e-4, 1e-2, 1e-1, 1.0}

	for r := 0; r < nRounds; r++ {
		etaV := matVec(Xs, n, p, b)
		em, es := meanStd(etaV)
		if es < 1e-6 {
			es = 1e-6
		}
		etaN := make([]float64, n)
		for i := 0; i < n; i++ {
			etaN[i] = (etaV[i] - em) / es
		}
		link, _ := fitSplineLinkWeighted(etaN, yWork, wNorm, nKnots, spReg)

		bv := make([]float64, p)
		for j := 0; j < p; j++ {
			bv[j] = b[j] / es
		}

		// Exact unclipped Newton with SPD Gauss-Newton fallback + Armijo backtracking
		loss, grad, _, dmu, ddmu, res := evalState(bv, link)
		conv := norm2(grad) <= gtol
		nit := 0
		for iter := 1; iter <= maxIter && !conv; iter++ {
			nit = iter
			for i := 0; i < n; i++ {
				wi := 1.0
				if wNorm != nil {
					wi = wNorm[i]
				}
				hVec[i] = (wi * (dmu[i]*dmu[i] + res[i]*ddmu[i])) / nf
				gnVec[i] = (wi * dmu[i] * dmu[i]) / nf
			}
			for j := 0; j < p; j++ {
				negGrad[j] = -grad[j]
			}
			H := matTWMat(Xs, hVec, n, p)
			for j := 0; j < p; j++ {
				H[j*p+j] += l2PerCol[j]
			}
			var step []float64
			if cand, cerr := solveSymCholesky(H, negGrad, p); cerr == nil && dot(cand, grad) < 0 {
				step = cand
			} else {
				Hgn := matTWMat(Xs, gnVec, n, p)
				for j := 0; j < p; j++ {
					Hgn[j*p+j] += l2PerCol[j]
				}
				for _, damp := range gnSched {
					if damp > 0 {
						for j := 0; j < p; j++ {
							Hgn[j*p+j] += damp
						}
					}
					if cand, cerr := solveSymCholesky(Hgn, negGrad, p); cerr == nil && dot(cand, grad) < 0 {
						step = cand
						break
					}
				}
			}
			if step == nil {
				step = make([]float64, p)
				copy(step, negGrad)
			}
			dg := dot(step, grad)
			alpha := 1.0
			accepted := false
			for ls := 0; ls < 25; ls++ {
				for j := 0; j < p; j++ {
					bvNew[j] = bv[j] + alpha*step[j]
				}
				lNew, gNew, _, dmuNew, ddmuNew, resNew := evalState(bvNew, link)
				if !math.IsNaN(lNew) && !math.IsInf(lNew, 0) && lNew <= loss+1e-4*alpha*dg {
					for j := 0; j < p; j++ {
						stepDiff[j] = bvNew[j] - bv[j]
						bv[j] = bvNew[j]
					}
					loss, grad, dmu, ddmu, res = lNew, gNew, dmuNew, ddmuNew, resNew
					accepted = true
					break
				}
				alpha *= 0.5
			}
			if !accepted {
				break
			}
			if norm2(grad) <= gtol || norm2(stepDiff) <= 1e-12*(1.0+norm2(bv)) {
				conv = true
				break
			}
		}
		if nit > maxNit {
			maxNit = nit
		}
		if !conv {
			allConv = false
		}
		bnNew := norm2(bv)
		if bnNew > 1e-8 {
			for j := 0; j < p; j++ {
				b[j] = bv[j] / bnNew
			}
		}
	}

	etaFinal := matVec(Xs, n, p, b)
	em, es := meanStd(etaFinal)
	if es < 1e-6 {
		es = 1e-6
	}
	etaN := make([]float64, n)
	for i := 0; i < n; i++ {
		etaN[i] = (etaFinal[i] - em) / es
	}
	linkFinal, _ := fitSplineLinkWeighted(etaN, yWork, wNorm, nKnots, spReg)
	return AdditiveSIMModel{
		ColMean: colMean, ColStd: colStd,
		YMean: yMean, YStd: yStd,
		B: b, EtaMean: em, EtaStd: es, Link: linkFinal,
		L2Reg: l2PerCol[0], Converged: allConv, MaxNit: maxNit,
	}
}

// normLogPhiAndMills computes log(Phi(z)) and inverse Mills ratio phi(z)/Phi(z) stably for all z.
func normLogPhiAndMills(z float64) (logPhi, mills float64) {
	const logSqrt2Pi = 0.9189385332046727
	if z > -6.0 {
		phiZ := math.Exp(-0.5*z*z - logSqrt2Pi)
		PhiZ := 0.5 * math.Erfc(-z/math.Sqrt2)
		if PhiZ < 1e-300 {
			PhiZ = 1e-300
		}
		return math.Log(PhiZ), phiZ / PhiZ
	}
	// Asymptotic expansion for extreme negative tail z <= -6:
	// Phi(z) ~ phi(z) * (-1/z) * (1 - 1/z^2 + 3/z^4 - 15/z^6)
	iz := 1.0 / z
	iz2 := iz * iz
	series := 1.0 - iz2 + 3.0*iz2*iz2 - 15.0*iz2*iz2*iz2
	if series < 0.1 {
		series = 0.1
	}
	logPhi = -0.5*z*z - logSqrt2Pi - math.Log(-z) + math.Log(series)
	mills = -z / series
	return logPhi, mills
}

type TobitSIMModel struct {
	ColMean   []float64  `json:"col_mean"`
	ColStd    []float64  `json:"col_std"`
	YScale    float64    `json:"y_scale"` // y_work = y / y_scale so floor c=0 stays at 0
	B         []float64  `json:"b"`
	EtaMean   float64    `json:"eta_mean"`
	EtaStd    float64    `json:"eta_std"`
	Sigma     float64    `json:"sigma"` // noise SD in y_work units
	Link      SplineLink `json:"link"`
	Converged bool       `json:"converged"`
}

func tobitSplineNLLAndGrad(B []float64, n, m int, colScale, yWork []float64, spReg float64, theta []float64) (float64, []float64) {
	// theta[0..m-1] = gS (scaled spline coeffs), theta[m] = log(sigma)
	logSig := theta[m]
	if logSig < -6.0 {
		logSig = -6.0
	} else if logSig > 4.0 {
		logSig = 4.0
	}
	sig := math.Exp(logSig)
	invSig := 1.0 / sig
	gRaw := make([]float64, m)
	for j := 0; j < m; j++ {
		gRaw[j] = theta[j] / colScale[j]
	}
	mu := matVec(B, n, m, gRaw)
	nf := float64(n)
	nll := 0.0
	dMu := make([]float64, n)
	dLogSig := 0.0
	for i := 0; i < n; i++ {
		if yWork[i] <= 1e-9 {
			z := -mu[i] * invSig
			lp, mills := normLogPhiAndMills(z)
			nll -= lp
			dMu[i] = mills * invSig / nf
			dLogSig += (z * mills) / nf
		} else {
			r := (yWork[i] - mu[i]) * invSig
			nll += logSig + 0.5*r*r
			dMu[i] = -r * invSig / nf
			dLogSig += (1.0 - r*r) / nf
		}
	}
	reg := 0.0
	for j := 1; j < m; j++ {
		reg += spReg * theta[j] * theta[j]
	}
	loss := nll/nf + 0.5*reg
	gradGRaw := matTVec(B, n, m, dMu)
	grad := make([]float64, m+1)
	grad[0] = gradGRaw[0] / colScale[0]
	for j := 1; j < m; j++ {
		grad[j] = gradGRaw[j]/colScale[j] + spReg*theta[j]
	}
	grad[m] = dLogSig
	return loss, grad
}

func fitSplineLinkTobit(eta, yWork []float64, nKnots int, spReg float64, initLogSig float64) (SplineLink, float64) {
	linkInit, _ := fitSplineLinkContinuous(eta, yWork, nKnots, spReg)
	n := len(eta)
	B, _, m := splineBasisAndDeriv(eta, linkInit.Knots)
	theta0 := make([]float64, m+1)
	for j := 0; j < m; j++ {
		theta0[j] = linkInit.GRaw[j] * linkInit.ColScale[j]
	}
	theta0[m] = initLogSig
	obj := func(th []float64) (float64, []float64) {
		return tobitSplineNLLAndGrad(B, n, m, linkInit.ColScale, yWork, spReg, th)
	}
	res := minimizeBFGS(obj, theta0, 120, 1e-6)
	gRaw := make([]float64, m)
	for j := 0; j < m; j++ {
		gRaw[j] = res.X[j] / linkInit.ColScale[j]
	}
	sig := math.Exp(res.X[m])
	if sig < 1e-3 {
		sig = 1e-3
	}
	return SplineLink{Knots: linkInit.Knots, GRaw: gRaw, ColScale: linkInit.ColScale}, sig
}

func tobitIndexNLLAndGrad(Xs []float64, n, p int, yWork []float64, link SplineLink, l2PerCol []float64, bvAndLogSig []float64) (float64, []float64) {
	bv := bvAndLogSig[:p]
	logSig := bvAndLogSig[p]
	if logSig < -6.0 {
		logSig = -6.0
	} else if logSig > 4.0 {
		logSig = 4.0
	}
	sig := math.Exp(logSig)
	invSig := 1.0 / sig
	ev := matVec(Xs, n, p, bv)
	B, dB, m := splineBasisAndDeriv(ev, link.Knots)
	mu := matVec(B, n, m, link.GRaw)
	dmu := matVec(dB, n, m, link.GRaw)
	nf := float64(n)
	nll := 0.0
	wRes := make([]float64, n)
	dLogSig := 0.0
	for i := 0; i < n; i++ {
		if yWork[i] <= 1e-9 {
			z := -mu[i] * invSig
			lp, mills := normLogPhiAndMills(z)
			nll -= lp
			wRes[i] = (mills * invSig * dmu[i]) / nf
			dLogSig += (z * mills) / nf
		} else {
			r := (yWork[i] - mu[i]) * invSig
			nll += logSig + 0.5*r*r
			wRes[i] = (-r * invSig * dmu[i]) / nf
			dLogSig += (1.0 - r*r) / nf
		}
	}
	reg := 0.0
	for j := 0; j < p; j++ {
		reg += l2PerCol[j] * bv[j] * bv[j]
	}
	loss := nll/nf + 0.5*reg
	gradB := matTVec(Xs, n, p, wRes)
	grad := make([]float64, p+1)
	for j := 0; j < p; j++ {
		grad[j] = gradB[j] + l2PerCol[j]*bv[j]
	}
	grad[p] = dLogSig
	return loss, grad
}

// FitTobitSIMBlockL2 fits left-censored (at y <= 0) Tobit monotone-link SIM with block-wise L2.
func FitTobitSIMBlockL2(X []float64, n, p int, y []float64, nKnots, nRounds int, l2PerCol []float64, spReg float64) TobitSIMModel {
	gauss := FitAdditiveSIMBlockL2(X, n, p, y, nKnots, max(2, nRounds-2), l2PerCol, spReg)
	_, yScale := meanStd(y)
	if yScale <= 1e-30 {
		yScale = 1.0
	}
	yWork := make([]float64, n)
	for i := 0; i < n; i++ {
		yWork[i] = y[i] / yScale
	}
	Xs := applyStandardize(X, n, p, gauss.ColMean, gauss.ColStd)
	b := make([]float64, p)
	copy(b, gauss.B)
	sig := 0.4
	allConv := true
	for r := 0; r < nRounds; r++ {
		etaV := matVec(Xs, n, p, b)
		em, es := meanStd(etaV)
		if es < 1e-6 {
			es = 1e-6
		}
		etaN := make([]float64, n)
		for i := 0; i < n; i++ {
			etaN[i] = (etaV[i] - em) / es
		}
		link, sigNew := fitSplineLinkTobit(etaN, yWork, nKnots, spReg, math.Log(sig))
		sig = sigNew

		th0 := make([]float64, p+1)
		for j := 0; j < p; j++ {
			th0[j] = b[j] / es
		}
		th0[p] = math.Log(sig)
		obj := func(th []float64) (float64, []float64) {
			return tobitIndexNLLAndGrad(Xs, n, p, yWork, link, l2PerCol, th)
		}
		res := minimizeBFGS(obj, th0, 150, 1e-6)
		if !res.Converged {
			allConv = false
		}
		bn := norm2(res.X[:p])
		if bn > 1e-8 {
			for j := 0; j < p; j++ {
				b[j] = res.X[j] / bn
			}
		}
		sig = math.Exp(res.X[p])
		if sig < 1e-3 {
			sig = 1e-3
		}
	}
	etaFinal := matVec(Xs, n, p, b)
	em, es := meanStd(etaFinal)
	if es < 1e-6 {
		es = 1e-6
	}
	etaN := make([]float64, n)
	for i := 0; i < n; i++ {
		etaN[i] = (etaFinal[i] - em) / es
	}
	linkFinal, sigFinal := fitSplineLinkTobit(etaN, yWork, nKnots, spReg, math.Log(sig))
	return TobitSIMModel{
		ColMean: gauss.ColMean, ColStd: gauss.ColStd,
		YScale: yScale, B: b, EtaMean: em, EtaStd: es, Sigma: sigFinal,
		Link: linkFinal, Converged: allConv,
	}
}

func (m *TobitSIMModel) Predict(X []float64, n, p int) (predExp []float64, muLatent []float64, pActive []float64) {
	Xs := applyStandardize(X, n, p, m.ColMean, m.ColStd)
	etaRaw := matVec(Xs, n, p, m.B)
	etaN := make([]float64, n)
	for i := 0; i < n; i++ {
		etaN[i] = (etaRaw[i] - m.EtaMean) / m.EtaStd
	}
	B, _, k := splineBasisAndDeriv(etaN, m.Link.Knots)
	muWork := matVec(B, n, k, m.Link.GRaw)
	predExp = make([]float64, n)
	muLatent = make([]float64, n)
	pActive = make([]float64, n)
	const invSqrt2Pi = 0.3989422804014327
	for i := 0; i < n; i++ {
		mu := muWork[i]
		muLatent[i] = m.YScale * mu
		z := mu / m.Sigma
		Phi := 0.5 * math.Erfc(-z/math.Sqrt2)
		phi := invSqrt2Pi * math.Exp(-0.5*z*z)
		pActive[i] = Phi
		predExp[i] = m.YScale * (Phi*mu + m.Sigma*phi)
	}
	return predExp, muLatent, pActive
}

