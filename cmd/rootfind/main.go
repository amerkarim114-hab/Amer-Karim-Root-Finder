// Command rootfind solves f(x) = 0 and prints every iteration.
//
//	rootfind -f sqrt2 -a 0 -b 2 -method bisection
//	rootfind -f cosx -x0 1 -method newton
//	rootfind -f kepler -a 0 -b 3.14159 -method brent -ecc 0.5 -mean 1.0
package main

import (
	"flag"
	"fmt"
	"math"
	"os"

	rf "github.com/amerkarim114-hab/Amer-Karim-Root-Finder"
)

type problem struct {
	name  string
	f     rf.F
	df    rf.F // nil when no analytic derivative is available
	exact float64
	hasEx bool
}

func problems(ecc, mean float64) []problem {
	return []problem{
		{"sqrt2", func(x float64) float64 { return x*x - 2 }, func(x float64) float64 { return 2 * x },
			math.Sqrt2, true},
		{"cosx", func(x float64) float64 { return math.Cos(x) - x }, func(x float64) float64 { return -math.Sin(x) - 1 },
			0.7390851332151607, true},
		{"cubic", func(x float64) float64 { return x*x*x - 2*x - 5 }, func(x float64) float64 { return 3*x*x - 2 },
			2.0945514815423265, true},
		{"sin", math.Sin, math.Cos, math.Pi, true},
		{"exp2", func(x float64) float64 { return math.Exp(x) - 2 }, math.Exp, math.Ln2, true},
		{"kepler", func(x float64) float64 { return x - ecc*math.Sin(x) - mean },
			func(x float64) float64 { return 1 - ecc*math.Cos(x) }, 0, false},
	}
}

func main() {
	var (
		fname  = flag.String("f", "sqrt2", "problem: sqrt2, cosx, cubic, sin, exp2, kepler")
		method = flag.String("method", "hybrid", "bisection, newton, secant, hybrid, brent")
		a      = flag.Float64("a", 0, "lower bound of the bracket")
		b      = flag.Float64("b", 2, "upper bound of the bracket")
		x0     = flag.Float64("x0", 1, "starting point for newton and secant")
		tol    = flag.Float64("tol", 1e-12, "tolerance")
		maxIt  = flag.Int("max", 100, "maximum iterations")
		ecc    = flag.Float64("ecc", 0.5, "eccentricity for the kepler problem")
		mean   = flag.Float64("mean", 1.0, "mean anomaly for the kepler problem")
	)
	flag.Parse()

	var p problem
	found := false
	for _, cand := range problems(*ecc, *mean) {
		if cand.name == *fname {
			p, found = cand, true
			break
		}
	}
	if !found {
		fmt.Fprintf(os.Stderr, "unknown problem %q\n", *fname)
		flag.Usage()
		os.Exit(2)
	}

	opts := []rf.Option{rf.WithTolerance(*tol), rf.WithMaxIterations(*maxIt)}
	var res rf.Result
	var err error
	switch *method {
	case "bisection":
		res, err = rf.Bisection(p.f, *a, *b, opts...)
	case "newton":
		if p.df != nil {
			res, err = rf.Newton(p.f, p.df, *x0, opts...)
		} else {
			res, err = rf.NewtonNumeric(p.f, *x0, opts...)
		}
	case "secant":
		res, err = rf.Secant(p.f, *x0, *x0+0.5, opts...)
	case "hybrid":
		res, err = rf.Hybrid(p.f, *a, *b, opts...)
	case "brent":
		res, err = rf.Brent(p.f, *a, *b, opts...)
	default:
		fmt.Fprintf(os.Stderr, "unknown method %q\n", *method)
		os.Exit(2)
	}

	fmt.Printf("problem %s, method %s, tolerance %g\n", p.name, *method, *tol)
	if res.Method != "" {
		fmt.Printf("%6s %20s %14s %12s\n", "iter", "x", "f(x)", "step")
		for _, s := range res.Log {
			fmt.Printf("%6d %20.12f %14.3e %12.3e\n", s.N, s.X, s.FX, s.Step)
		}
		fmt.Printf("root %.15f\n", res.Root)
		fmt.Printf("f(root) %.3e\n", res.FAt)
		fmt.Printf("iterations %d\n", res.Iters)
		if p.hasEx {
			fmt.Printf("exact %.15f\n", p.exact)
			fmt.Printf("error %.3e\n", math.Abs(res.Root-p.exact))
		}
	}
	if err != nil {
		fmt.Fprintln(os.Stderr, "warning:", err)
		os.Exit(1)
	}
}
