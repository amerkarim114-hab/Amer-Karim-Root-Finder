package rootfinder

import (
	"errors"
	"math"
	"testing"
)

const (
	sqrt2 = 1.4142135623730950488
	ln2   = 0.69314718055994530942
	pi    = 3.1415926535897932385
	// The classic cubic x^3 - 2x - 5 has one real root near 2.0945514815.
	cubicRoot = 2.0945514815423265
)

func TestBisectionSquareRootOfTwo(t *testing.T) {
	f := func(x float64) float64 { return x*x - 2 }
	r, err := Bisection(f, 0, 2, WithTolerance(1e-12))
	if err != nil {
		t.Fatal(err)
	}
	if math.Abs(r.Root-sqrt2) > 1e-10 {
		t.Fatalf("root %.15f, want %.15f", r.Root, sqrt2)
	}
	if math.Abs(r.FAt) > 1e-10 {
		t.Fatalf("f(root) = %v, want near 0", r.FAt)
	}
	if r.Method != "bisection" || r.Iters != len(r.Log) {
		t.Fatalf("metadata wrong: %+v", r)
	}
	// Bisection halves the bracket, so the step never grows.
	for i := 2; i < len(r.Log); i++ {
		if r.Log[i].Step > r.Log[i-1].Step+1e-12 {
			t.Fatalf("step grew at iteration %d", i)
		}
	}
}

func TestNewtonIsQuadratic(t *testing.T) {
	f := func(x float64) float64 { return x*x - 2 }
	df := func(x float64) float64 { return 2 * x }
	r, err := Newton(f, df, 1, WithTolerance(1e-15))
	if err != nil {
		t.Fatal(err)
	}
	if math.Abs(r.Root-sqrt2) > 1e-14 {
		t.Fatalf("root %.16f", r.Root)
	}
	if r.Iters > 6 {
		t.Fatalf("Newton took %d iterations, expected a handful", r.Iters)
	}
	// Near the root the error should roughly square each step.
	if len(r.Log) >= 3 {
		e1 := math.Abs(r.Log[len(r.Log)-2].X - sqrt2)
		e2 := math.Abs(r.Log[len(r.Log)-1].X - sqrt2)
		if e2 > e1 && e1 > 1e-12 {
			t.Fatalf("error did not shrink: %v then %v", e1, e2)
		}
	}
}

func TestNewtonNumericMatchesAnalytic(t *testing.T) {
	f := func(x float64) float64 { return math.Cos(x) - x }
	ra, err := Newton(f, func(x float64) float64 { return -math.Sin(x) - 1 }, 1, WithTolerance(1e-13))
	if err != nil {
		t.Fatal(err)
	}
	rn, err := NewtonNumeric(f, 1, WithTolerance(1e-13))
	if err != nil {
		t.Fatal(err)
	}
	if math.Abs(ra.Root-rn.Root) > 1e-9 {
		t.Fatalf("analytic %.15f vs numeric %.15f", ra.Root, rn.Root)
	}
}

func TestSecantCosineFixedPoint(t *testing.T) {
	f := func(x float64) float64 { return math.Cos(x) - x }
	r, err := Secant(f, 0, 1, WithTolerance(1e-14))
	if err != nil {
		t.Fatal(err)
	}
	const want = 0.7390851332151607
	if math.Abs(r.Root-want) > 1e-12 {
		t.Fatalf("root %.16f want %.16f", r.Root, want)
	}
}

func TestHybridSurvivesAPoorStart(t *testing.T) {
	// Newton from x = 0 stalls on this function (derivative -2, step leaves the basin);
	// the hybrid keeps the bracket and still converges.
	f := func(x float64) float64 { return x*x*x - 2*x + 2 }
	r, err := Hybrid(f, -2, 0, WithTolerance(1e-12))
	if err != nil {
		t.Fatal(err)
	}
	if math.Abs(f(r.Root)) > 1e-9 {
		t.Fatalf("f(root) = %v", f(r.Root))
	}
	if r.Root < -2 || r.Root > 0 {
		t.Fatalf("root %v left the bracket", r.Root)
	}
}

func TestBrentBeatsBisection(t *testing.T) {
	f := func(x float64) float64 { return x*x*x - 2*x - 5 }
	bi, err := Bisection(f, 2, 3, WithTolerance(1e-12))
	if err != nil {
		t.Fatal(err)
	}
	br, err := Brent(f, 2, 3, WithTolerance(1e-12))
	if err != nil {
		t.Fatal(err)
	}
	if math.Abs(br.Root-cubicRoot) > 1e-10 {
		t.Fatalf("brent root %.15f want %.15f", br.Root, cubicRoot)
	}
	if math.Abs(bi.Root-cubicRoot) > 1e-10 {
		t.Fatalf("bisection root %.15f", bi.Root)
	}
	if br.Iters >= bi.Iters {
		t.Fatalf("brent used %d iterations, bisection %d", br.Iters, bi.Iters)
	}
}

func TestKnownRoots(t *testing.T) {
	cases := []struct {
		name string
		f    F
		a, b float64
		want float64
	}{
		{"sin on [3,4]", math.Sin, 3, 4, pi},
		{"exp(x)-2 on [0,1]", func(x float64) float64 { return math.Exp(x) - 2 }, 0, 1, ln2},
		{"cubic on [2,3]", func(x float64) float64 { return x*x*x - 2*x - 5 }, 2, 3, cubicRoot},
		{"log(x)-1 on [1,4]", func(x float64) float64 { return math.Log(x) - 1 }, 1, 4, math.E},
	}
	for _, c := range cases {
		for _, m := range []string{"bisection", "hybrid", "brent"} {
			var r Result
			var err error
			switch m {
			case "bisection":
				r, err = Bisection(c.f, c.a, c.b, WithTolerance(1e-13))
			case "hybrid":
				r, err = Hybrid(c.f, c.a, c.b, WithTolerance(1e-13))
			case "brent":
				r, err = Brent(c.f, c.a, c.b, WithTolerance(1e-13))
			}
			if err != nil {
				t.Fatalf("%s via %s: %v", c.name, m, err)
			}
			if math.Abs(r.Root-c.want) > 1e-9 {
				t.Fatalf("%s via %s: root %.15f want %.15f", c.name, m, r.Root, c.want)
			}
		}
	}
}

func TestRootAtAnEndpoint(t *testing.T) {
	f := func(x float64) float64 { return x - 1 }
	for _, m := range []string{"bisection", "hybrid", "brent"} {
		var r Result
		var err error
		switch m {
		case "bisection":
			r, err = Bisection(f, 1, 5)
		case "hybrid":
			r, err = Hybrid(f, 1, 5)
		case "brent":
			r, err = Brent(f, 1, 5)
		}
		if err != nil {
			t.Fatalf("%s: %v", m, err)
		}
		if math.Abs(r.Root-1) > 1e-12 {
			t.Fatalf("%s: root at endpoint, got %.15f", m, r.Root)
		}
	}
}

func TestNoSignChangeIsReported(t *testing.T) {
	f := func(x float64) float64 { return x*x + 1 }
	for _, solve := range []func() (Result, error){
		func() (Result, error) { return Bisection(f, -1, 1) },
		func() (Result, error) { return Hybrid(f, -1, 1) },
		func() (Result, error) { return Brent(f, -1, 1) },
	} {
		if _, err := solve(); !errors.Is(err, ErrNoSignChange) {
			t.Fatalf("want ErrNoSignChange, got %v", err)
		}
	}
}

func TestBadArguments(t *testing.T) {
	f := math.Sin
	if _, err := Bisection(f, 1, 1); !errors.Is(err, ErrBadInterval) {
		t.Fatalf("a == b: got %v", err)
	}
	if _, err := Bisection(f, 2, 1); !errors.Is(err, ErrBadInterval) {
		t.Fatalf("a > b: got %v", err)
	}
	if _, err := Bisection(f, math.NaN(), 1); !errors.Is(err, ErrBadInterval) {
		t.Fatalf("NaN: got %v", err)
	}
	if _, err := Bisection(f, 0, 1, WithTolerance(0)); !errors.Is(err, ErrBadTolerance) {
		t.Fatalf("zero tolerance: got %v", err)
	}
	if _, err := Bisection(f, 3, 4, WithMaxIterations(0)); !errors.Is(err, ErrNoConvergence) {
		t.Fatalf("zero iterations: got %v", err)
	}
	if _, err := Newton(f, func(float64) float64 { return 0 }, 1); !errors.Is(err, ErrZeroDerivative) {
		t.Fatalf("zero derivative: got %v", err)
	}
	if _, err := Secant(f, 1, 1); !errors.Is(err, ErrBadInterval) {
		t.Fatalf("secant x0 == x1: got %v", err)
	}
}

func TestIterationLimitIsReported(t *testing.T) {
	f := func(x float64) float64 { return x*x - 2 }
	_, err := Bisection(f, 0, 2, WithTolerance(1e-15), WithMaxIterations(2))
	if !errors.Is(err, ErrNoConvergence) {
		t.Fatalf("want ErrNoConvergence, got %v", err)
	}
}

func TestPolynomialRoots(t *testing.T) {
	got := PolynomialRoots(1, -5, 6)
	if len(got) != 2 || math.Abs(got[0]-2) > 1e-12 || math.Abs(got[1]-3) > 1e-12 {
		t.Fatalf("x^2-5x+6: got %v", got)
	}
	if got := PolynomialRoots(1, 0, 1); got != nil {
		t.Fatalf("x^2+1 must have no real roots, got %v", got)
	}
	if got := PolynomialRoots(1, -2, 1); len(got) != 1 || math.Abs(got[0]-1) > 1e-12 {
		t.Fatalf("(x-1)^2: got %v", got)
	}
	if got := PolynomialRoots(0, 2, -4); len(got) != 1 || math.Abs(got[0]-2) > 1e-12 {
		t.Fatalf("2x-4: got %v", got)
	}
	if got := PolynomialRoots(0, 0, 5); got != nil {
		t.Fatalf("constant 5 has no root, got %v", got)
	}
	// Large coefficients: the stable form must not lose the small root.
	got = PolynomialRoots(1, -1e8, 1)
	if len(got) != 2 {
		t.Fatalf("expected two roots, got %v", got)
	}
	if math.Abs(got[0]*got[1]-1) > 1e-6 {
		t.Fatalf("product of roots should be 1, got %v", got[0]*got[1])
	}
}

func TestNoNaNAnywhereInTheLog(t *testing.T) {
	// A NaN in a public field is a bug even when the root itself is right: it poisons
	// anything that formats or plots the log.
	f := func(x float64) float64 { return x*x*x - 2*x - 5 }
	solvers := map[string]func() (Result, error){
		"bisection": func() (Result, error) { return Bisection(f, 2, 3) },
		"hybrid":    func() (Result, error) { return Hybrid(f, 2, 3) },
		"brent":     func() (Result, error) { return Brent(f, 2, 3) },
		"secant":    func() (Result, error) { return Secant(f, 2, 3) },
		"newton":    func() (Result, error) { return NewtonNumeric(f, 2.5) },
	}
	for name, solve := range solvers {
		r, err := solve()
		if err != nil {
			t.Fatalf("%s: %v", name, err)
		}
		if math.IsNaN(r.Root) || math.IsNaN(r.FAt) {
			t.Fatalf("%s: root or f(root) is NaN", name)
		}
		for _, s := range r.Log {
			if math.IsNaN(s.X) || math.IsNaN(s.FX) || math.IsNaN(s.Step) {
				t.Fatalf("%s: NaN in log at iteration %d: %+v", name, s.N, s)
			}
		}
		if len(r.Log) > 0 && r.Log[0].Step != 0 {
			t.Fatalf("%s: first step should be 0, got %v", name, r.Log[0].Step)
		}
	}
}

// TestHybridBeatsBisection pins the property that makes the hybrid worth having:
// it must use far fewer iterations than plain bisection, and its iterates must
// walk steadily towards the root (a secant step through the last two iterates,
// guarded by the bracket). A regression to "bisection with an occasional secant
// step from a bracket end" makes this test fail: that version needed 16 steps and
// its error bounced between 1e-12 and 1e-3.
func TestHybridBeatsBisection(t *testing.T) {
	cubic := func(x float64) float64 { return x*x*x - 2*x - 5 }
	const exact = 2.0945514815423265
	opts := []Option{WithTolerance(1e-12)}

	bi, err := Bisection(cubic, 2, 3, opts...)
	if err != nil {
		t.Fatalf("bisection: %v", err)
	}
	hy, err := Hybrid(cubic, 2, 3, opts...)
	if err != nil {
		t.Fatalf("hybrid: %v", err)
	}
	if hy.Iters >= bi.Iters {
		t.Fatalf("hybrid took %d iterations, bisection took %d: hybrid must be faster", hy.Iters, bi.Iters)
	}
	if hy.Iters > 10 {
		t.Fatalf("hybrid took %d iterations, want <= 10", hy.Iters)
	}
	if math.Abs(hy.Root-exact) > 1e-12 {
		t.Fatalf("hybrid root = %.17g, want %.17g", hy.Root, exact)
	}
	prev := math.Inf(1)
	for _, s := range hy.Log {
		e := math.Abs(s.X - exact)
		if e > prev {
			t.Fatalf("hybrid error grew at iteration %d: %.3e after %.3e", s.N, e, prev)
		}
		prev = e
	}
}
