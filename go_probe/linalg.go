package main

import (
	"fmt"
	"math"
	"sort"
)

func dot(a, b []float64) float64 {
	s := 0.0
	for i := range a {
		s += a[i] * b[i]
	}
	return s
}

func norm2(a []float64) float64 {
	return math.Sqrt(dot(a, a))
}

func meanStd(a []float64) (float64, float64) {
	if len(a) == 0 {
		return 0, 0
	}
	s := 0.0
	for _, v := range a {
		s += v
	}
	m := s / float64(len(a))
	ss := 0.0
	for _, v := range a {
		d := v - m
		ss += d * d
	}
	return m, math.Sqrt(ss / float64(len(a)))
}

func matTWMat(A []float64, w []float64, n, p int) []float64 {
	G := make([]float64, p*p)
	for i := 0; i < n; i++ {
		wi := w[i]
		if wi == 0 {
			continue
		}
		row := A[i*p : (i+1)*p]
		for j := 0; j < p; j++ {
			aj := row[j]
			if aj == 0 {
				continue
			}
			waj := wi * aj
			gj := G[j*p : (j+1)*p]
			for k := j; k < p; k++ {
				gj[k] += waj * row[k]
			}
		}
	}
	for j := 0; j < p; j++ {
		for k := 0; k < j; k++ {
			G[j*p+k] = G[k*p+j]
		}
	}
	return G
}

func solveSymCholesky(G []float64, b []float64, p int) ([]float64, error) {
	L := make([]float64, p*p)
	for i := 0; i < p; i++ {
		for j := 0; j <= i; j++ {
			s := G[i*p+j]
			for k := 0; k < j; k++ {
				s -= L[i*p+k] * L[j*p+k]
			}
			if i == j {
				if s <= 1e-15 || math.IsNaN(s) {
					return nil, fmt.Errorf("non-SPD matrix at diag %d: %g", i, s)
				}
				L[i*p+i] = math.Sqrt(s)
			} else {
				L[i*p+j] = s / L[j*p+j]
			}
		}
	}
	// Forward solve L y = b
	y := make([]float64, p)
	for i := 0; i < p; i++ {
		s := b[i]
		for k := 0; k < i; k++ {
			s -= L[i*p+k] * y[k]
		}
		y[i] = s / L[i*p+i]
	}
	// Back solve L^T x = y
	x := make([]float64, p)
	for i := p - 1; i >= 0; i-- {
		s := y[i]
		for k := i + 1; k < p; k++ {
			s -= L[k*p+i] * x[k]
		}
		x[i] = s / L[i*p+i]
	}
	return x, nil
}

func matTMat(A []float64, n, p int) []float64 {
	G := make([]float64, p*p)
	for i := 0; i < n; i++ {
		row := A[i*p : (i+1)*p]
		for j := 0; j < p; j++ {
			aj := row[j]
			if aj == 0 {
				continue
			}
			gj := G[j*p : (j+1)*p]
			for k := j; k < p; k++ {
				gj[k] += aj * row[k]
			}
		}
	}
	for j := 0; j < p; j++ {
		for k := 0; k < j; k++ {
			G[j*p+k] = G[k*p+j]
		}
	}
	return G
}

func matTVec(A []float64, n, p int, v []float64) []float64 {
	out := make([]float64, p)
	for i := 0; i < n; i++ {
		vi := v[i]
		if vi == 0 {
			continue
		}
		row := A[i*p : (i+1)*p]
		for j := 0; j < p; j++ {
			out[j] += row[j] * vi
		}
	}
	return out
}

func matVec(A []float64, n, p int, v []float64) []float64 {
	out := make([]float64, n)
	for i := 0; i < n; i++ {
		row := A[i*p : (i+1)*p]
		s := 0.0
		for j := 0; j < p; j++ {
			s += row[j] * v[j]
		}
		out[i] = s
	}
	return out
}

func solveSymRidge(G []float64, b []float64, p int) ([]float64, error) {
	A := make([]float64, p*p)
	copy(A, G)
	rhs := make([]float64, p)
	copy(rhs, b)
	for i := 0; i < p; i++ {
		piv := i
		maxV := math.Abs(A[i*p+i])
		for r := i + 1; r < p; r++ {
			if v := math.Abs(A[r*p+i]); v > maxV {
				maxV = v
				piv = r
			}
		}
		if maxV < 1e-18 {
			return nil, fmt.Errorf("singular matrix at row %d", i)
		}
		if piv != i {
			for c := i; c < p; c++ {
				A[i*p+c], A[piv*p+c] = A[piv*p+c], A[i*p+c]
			}
			rhs[i], rhs[piv] = rhs[piv], rhs[i]
		}
		diag := A[i*p+i]
		for r := i + 1; r < p; r++ {
			fac := A[r*p+i] / diag
			if fac == 0 {
				continue
			}
			for c := i; c < p; c++ {
				A[r*p+c] -= fac * A[i*p+c]
			}
			rhs[r] -= fac * rhs[i]
		}
	}
	x := make([]float64, p)
	for i := p - 1; i >= 0; i-- {
		s := rhs[i]
		for c := i + 1; c < p; c++ {
			s -= A[i*p+c] * x[c]
		}
		x[i] = s / A[i*p+i]
	}
	return x, nil
}

type BFGSResult struct {
	X         []float64
	Fun       float64
	GradNorm  float64
	Nit       int
	Converged bool
}

// minimizeBFGS runs two-loop L-BFGS (m=10) with Armijo backtracking line search (O(m*n) per iter).
func minimizeBFGS(obj func([]float64) (float64, []float64), x0 []float64, maxIter int, gtol float64) BFGSResult {
	const mHist = 10
	n := len(x0)
	x := make([]float64, n)
	copy(x, x0)
	f, g := obj(x)
	gnorm := norm2(g)
	if gnorm <= gtol {
		return BFGSResult{X: x, Fun: f, GradNorm: gnorm, Nit: 0, Converged: true}
	}
	var sHist, yHist [][]float64
	var rhoHist []float64
	gamma := 1.0
	nit := 0
	converged := false
	q := make([]float64, n)
	d := make([]float64, n)
	xNew := make([]float64, n)
	for iter := 1; iter <= maxIter; iter++ {
		nit = iter
		copy(q, g)
		k := len(sHist)
		alphas := make([]float64, k)
		for i := k - 1; i >= 0; i-- {
			al := rhoHist[i] * dot(sHist[i], q)
			alphas[i] = al
			yi := yHist[i]
			for j := 0; j < n; j++ {
				q[j] -= al * yi[j]
			}
		}
		for j := 0; j < n; j++ {
			d[j] = gamma * q[j]
		}
		for i := 0; i < k; i++ {
			be := rhoHist[i] * dot(yHist[i], d)
			sc := alphas[i] - be
			si := sHist[i]
			for j := 0; j < n; j++ {
				d[j] += sc * si[j]
			}
		}
		for j := 0; j < n; j++ {
			d[j] = -d[j]
		}
		dg := dot(d, g)
		if dg >= 0 {
			sHist = nil
			yHist = nil
			rhoHist = nil
			gamma = 1.0
			for j := 0; j < n; j++ {
				d[j] = -g[j]
			}
			dg = dot(d, g)
		}
		alpha := 1.0
		c1 := 1e-4
		var gNew []float64
		var fNew float64
		accepted := false
		for ls := 0; ls < 35; ls++ {
			for i := 0; i < n; i++ {
				xNew[i] = x[i] + alpha*d[i]
			}
			fNew, gNew = obj(xNew)
			if !math.IsNaN(fNew) && !math.IsInf(fNew, 0) && fNew <= f+c1*alpha*dg {
				accepted = true
				break
			}
			alpha *= 0.5
		}
		if !accepted {
			break
		}
		sVec := make([]float64, n)
		yVec := make([]float64, n)
		for i := 0; i < n; i++ {
			sVec[i] = xNew[i] - x[i]
			yVec[i] = gNew[i] - g[i]
		}
		sy := dot(sVec, yVec)
		yy := dot(yVec, yVec)
		copy(x, xNew)
		f = fNew
		g = gNew
		gnorm = norm2(g)
		if gnorm <= gtol || norm2(sVec) <= 1e-13*(1.0+norm2(x)) {
			converged = true
			break
		}
		if sy > 1e-12*norm2(sVec)*math.Sqrt(yy) && yy > 1e-20 {
			if len(sHist) == mHist {
				sHist = sHist[1:]
				yHist = yHist[1:]
				rhoHist = rhoHist[1:]
			}
			sHist = append(sHist, sVec)
			yHist = append(yHist, yVec)
			rhoHist = append(rhoHist, 1.0/sy)
			gamma = sy / yy
		}
	}
	return BFGSResult{X: x, Fun: f, GradNorm: gnorm, Nit: nit, Converged: converged}
}

func pearsonR(a, b []float64) float64 {
	if len(a) != len(b) || len(a) < 2 {
		return 0
	}
	ma, sa := meanStd(a)
	mb, sb := meanStd(b)
	if sa <= 1e-30 || sb <= 1e-30 {
		return 0
	}
	s := 0.0
	for i := range a {
		s += (a[i] - ma) * (b[i] - mb)
	}
	return s / (float64(len(a)) * sa * sb)
}

func spearmanR(a, b []float64) float64 {
	if len(a) != len(b) || len(a) < 2 {
		return 0
	}
	rankVec := func(v []float64) []float64 {
		n := len(v)
		idx := make([]int, n)
		for i := range idx {
			idx[i] = i
		}
		sort.Slice(idx, func(i, j int) bool { return v[idx[i]] < v[idx[j]] })
		ranks := make([]float64, n)
		i := 0
		for i < n {
			j := i
			for j+1 < n && v[idx[j+1]] == v[idx[i]] {
				j++
			}
			avg := 0.5 * float64(i+j)
			for k := i; k <= j; k++ {
				ranks[idx[k]] = avg
			}
			i = j + 1
		}
		return ranks
	}
	return pearsonR(rankVec(a), rankVec(b))
}

func r2Score(yTrue, yPred []float64) float64 {
	m, _ := meanStd(yTrue)
	sst, sse := 0.0, 0.0
	for i := range yTrue {
		dt := yTrue[i] - m
		de := yTrue[i] - yPred[i]
		sst += dt * dt
		sse += de * de
	}
	if sst <= 1e-30 {
		return 0
	}
	return 1.0 - sse/sst
}

func rmseScore(yTrue, yPred []float64) float64 {
	sse := 0.0
	for i := range yTrue {
		de := yTrue[i] - yPred[i]
		sse += de * de
	}
	return math.Sqrt(sse / float64(len(yTrue)))
}
