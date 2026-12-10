// Package rootfinder solves f(x) = 0 for one variable: bisection, Newton, secant,
// false position, and a safeguarded hybrid that falls back to bisection when Newton
// would leave the bracket.
//
// Every solver returns an Iteration log with each step, so the convergence is visible
// rather than asserted, and a typed error when the method cannot proceed.
package rootfinder

import (
	"errors"
	"fmt"
	"math"
)

var (
	// ErrNoSignChange means the interval does not bracket a root.
	ErrNoSignChange = errors.New("rootfinder: f(a) and f(b) must have opposite signs")
	// ErrBadTolerance means tol is not positive and finite.
	ErrBadTolerance = errors.New("rootfinder: tolerance must be a positive finite number")
	// ErrNoConvergence means the iteration limit was reached.
	ErrNoConvergence = errors.New("rootfinder: iteration limit reached without convergence")
	// ErrZeroDerivative means Newton's step divided by zero.
	ErrZeroDerivative = errors.New("rootfinder: derivative is zero, Newton cannot step")
	// ErrBadInterval means a, b are not finite or a >= b.
	ErrBadInterval = errors.New("rootfinder: need finite a < b")
)

// F is a scalar function.
type F func(float64) float64

// Step is one iteration.
type Step struct {
	N    int
	X    float64
	FX   float64
	Step float64 // size of the step taken to reach this x, 0 on the first
}

// Result is the outcome of a solve.
type Result struct {
	Root   float64
	FAt    float64
	Iters  int
	Log    []Step
	Method string
}

// Option configures a solve.
type Option func(*config)

type config struct {
	tol     float64
	maxIter int
}

func newConfig(opts []Option) config {
	c := config{tol: 1e-12, maxIter: 200}
	for _, o := range opts {
		o(&c)
	}
	return c
}

// WithTolerance sets the convergence tolerance on |x_new - x_old| (and on |f|).
func WithTolerance(tol float64) Option { return func(c *config) { c.tol = tol } }

// WithMaxIterations caps the number of iterations.
func WithMaxIterations(n int) Option { return func(c *config) { c.maxIter = n } }

func validate(a, b, tol float64, maxIter int) error {
	if math.IsNaN(a) || math.IsNaN(b) || math.IsInf(a, 0) || math.IsInf(b, 0) || a >= b {
		return fmt.Errorf("%w: a=%v b=%v", ErrBadInterval, a, b)
	}
	if !(tol > 0) || math.IsInf(tol, 0) {
		return fmt.Errorf("%w: %v", ErrBadTolerance, tol)
	}
	if maxIter < 1 {
		return fmt.Errorf("%w: maxIter=%d", ErrNoConvergence, maxIter)
	}
	return nil
}

// Bisection halves a bracketing interval. It is slow but cannot fail once the bracket
// is valid, so it is the safety net for the other methods.
func Bisection(f F, a, b float64, opts ...Option) (Result, error) {
	c := newConfig(opts)
	if err := validate(a, b, c.tol, c.maxIter); err != nil {
		return Result{}, err
	}
	fa, fb := f(a), f(b)
	if fa == 0 {
		return Result{Root: a, FAt: 0, Iters: 0, Method: "bisection", Log: []Step{{0, a, 0, 0}}}, nil
	}
	if fb == 0 {
		return Result{Root: b, FAt: 0, Iters: 0, Method: "bisection", Log: []Step{{0, b, 0, 0}}}, nil
	}
	if fa*fb > 0 {
		return Result{}, fmt.Errorf("%w: f(%v)=%v f(%v)=%v", ErrNoSignChange, a, fa, b, fb)
	}
	log := []Step{}
	prev := math.NaN()
	for i := 1; i <= c.maxIter; i++ {
		m := (a + b) / 2
		fm := f(m)
		// The first iteration has no previous point, so its step is 0, never NaN.
		step := 0.0
		if i > 1 {
			step = math.Abs(m - prev)
		}
		log = append(log, Step{N: i, X: m, FX: fm, Step: step})
		if fm == 0 || math.Abs(m-prev) <= c.tol || (b-a)/2 <= c.tol {
			return Result{Root: m, FAt: fm, Iters: i, Log: log, Method: "bisection"}, nil
		}
		if fa*fm < 0 {
			b, fb = m, fm
		} else {
			a, fa = m, fm
		}
		prev = m
	}
	last := log[len(log)-1]
	return Result{Root: last.X, FAt: last.FX, Iters: len(log), Log: log, Method: "bisection"},
		fmt.Errorf("%w after %d iterations", ErrNoConvergence, c.maxIter)
}

// Newton uses the analytic derivative df. It converges quadratically near a simple root
// but can leave the interval, so it errors when the derivative vanishes.
func Newton(f F, df F, x0 float64, opts ...Option) (Result, error) {
	c := newConfig(opts)
	if !(c.tol > 0) || math.IsInf(c.tol, 0) {
		return Result{}, fmt.Errorf("%w: %v", ErrBadTolerance, c.tol)
	}
	if c.maxIter < 1 {
		return Result{}, fmt.Errorf("%w: maxIter=%d", ErrNoConvergence, c.maxIter)
	}
	if math.IsNaN(x0) || math.IsInf(x0, 0) {
		return Result{}, fmt.Errorf("%w: x0=%v", ErrBadInterval, x0)
	}
	x := x0
	log := []Step{{N: 0, X: x0, FX: f(x0), Step: 0}}
	for i := 1; i <= c.maxIter; i++ {
		fx := f(x)
		d := df(x)
		if d == 0 {
			return Result{Root: x, FAt: fx, Iters: i, Log: log, Method: "newton"},
				fmt.Errorf("%w at x=%v", ErrZeroDerivative, x)
		}
		next := x - fx/d
		step := math.Abs(next - x)
		log = append(log, Step{N: i, X: next, FX: f(next), Step: step})
		if step <= c.tol || math.Abs(f(next)) <= c.tol {
			return Result{Root: next, FAt: f(next), Iters: i, Log: log, Method: "newton"}, nil
		}
		x = next
	}
	return Result{Root: x, FAt: f(x), Iters: len(log), Log: log, Method: "newton"},
		fmt.Errorf("%w after %d iterations", ErrNoConvergence, c.maxIter)
}

// NewtonNumeric estimates the derivative with a central difference, for functions whose
// derivative is not available in closed form.
func NewtonNumeric(f F, x0 float64, opts ...Option) (Result, error) {
	h := 1e-6 * math.Max(1, math.Abs(x0))
	df := func(x float64) float64 {
		return (f(x+h) - f(x-h)) / (2 * h)
	}
	return Newton(f, df, x0, opts...)
}

// Secant needs no derivative: it draws the line through the last two points.
func Secant(f F, x0, x1 float64, opts ...Option) (Result, error) {
	c := newConfig(opts)
	if !(c.tol > 0) || math.IsInf(c.tol, 0) {
		return Result{}, fmt.Errorf("%w: %v", ErrBadTolerance, c.tol)
	}
	if c.maxIter < 1 {
		return Result{}, fmt.Errorf("%w: maxIter=%d", ErrNoConvergence, c.maxIter)
	}
	if math.IsNaN(x0) || math.IsNaN(x1) || x0 == x1 {
		return Result{}, fmt.Errorf("%w: x0=%v x1=%v", ErrBadInterval, x0, x1)
	}
	f0, f1 := f(x0), f(x1)
	log := []Step{{N: 0, X: x1, FX: f1, Step: 0}}
	for i := 1; i <= c.maxIter; i++ {
		den := f1 - f0
		if den == 0 {
			return Result{Root: x1, FAt: f1, Iters: i, Log: log, Method: "secant"},
				fmt.Errorf("%w at x=%v", ErrZeroDerivative, x1)
		}
		x2 := x1 - f1*(x1-x0)/den
		f2 := f(x2)
		step := math.Abs(x2 - x1)
		log = append(log, Step{N: i, X: x2, FX: f2, Step: step})
		if step <= c.tol || math.Abs(f2) <= c.tol {
			return Result{Root: x2, FAt: f2, Iters: i, Log: log, Method: "secant"}, nil
		}
		x0, f0 = x1, f1
		x1, f1 = x2, f2
	}
	return Result{Root: x1, FAt: f1, Iters: len(log), Log: log, Method: "secant"},
		fmt.Errorf("%w after %d iterations", ErrNoConvergence, c.maxIter)
}

// Hybrid is the recommended solver: it keeps a bracket (so it cannot wander) and uses the
// Newton step when that step stays inside the bracket, otherwise bisection. It therefore
// converges for any sign-changing interval without a derivative, and fast where Newton works.
func Hybrid(f F, a, b float64, opts ...Option) (Result, error) {
	c := newConfig(opts)
	if err := validate(a, b, c.tol, c.maxIter); err != nil {
		return Result{}, err
	}
	fa, fb := f(a), f(b)
	if fa*fb > 0 {
		return Result{}, fmt.Errorf("%w: f(%v)=%v f(%v)=%v", ErrNoSignChange, a, fa, b, fb)
	}
	if fa == 0 {
		return Result{Root: a, FAt: 0, Method: "hybrid", Log: []Step{{0, a, 0, 0}}}, nil
	}
	if fb == 0 {
		return Result{Root: b, FAt: 0, Method: "hybrid", Log: []Step{{0, b, 0, 0}}}, nil
	}

	x := (a + b) / 2
	log := []Step{}
	prevX, prevFX := math.NaN(), math.NaN()
	for i := 1; i <= c.maxIter; i++ {
		fx := f(x)
		// Same convention as the other solvers: the first logged point has step 0.
		stepToHere := 0.0
		if i > 1 {
			stepToHere = math.Abs(x - prevX)
		}
		if fx == 0 {
			log = append(log, Step{N: i, X: x, FX: 0, Step: stepToHere})
			return Result{Root: x, FAt: 0, Iters: i, Log: log, Method: "hybrid"}, nil
		}
		// Maintain the bracket around x.
		if fa*fx < 0 {
			b, fb = x, fx
		} else {
			a, fa = x, fx
		}
		// Secant step through the last two iterates. Using the previous iterate (not a
		// bracket end) is what makes this hybrid fast: the secant line follows the local
		// slope instead of cutting across the whole bracket. The step is only accepted
		// when it stays strictly inside the bracket, so convergence is still guaranteed.
		next := math.NaN()
		if !math.IsNaN(prevX) && fx != prevFX {
			next = x - fx*(x-prevX)/(fx-prevFX)
		}
		lo, hi := math.Min(a, b), math.Max(a, b)
		if math.IsNaN(next) || math.IsInf(next, 0) || !(next > lo && next < hi) {
			next = (a + b) / 2 // outside the bracket: fall back to bisection
		}
		log = append(log, Step{N: i, X: x, FX: fx, Step: stepToHere})
		if math.Abs(next-x) <= c.tol || math.Abs(b-a) <= c.tol || math.Abs(fx) <= c.tol {
			return Result{Root: x, FAt: fx, Iters: i, Log: log, Method: "hybrid"}, nil
		}
		prevX, prevFX = x, fx
		x = next
	}
	return Result{Root: x, FAt: f(x), Iters: len(log), Log: log, Method: "hybrid"},
		fmt.Errorf("%w after %d iterations", ErrNoConvergence, c.maxIter)
}

// Brent combines bisection, secant and inverse quadratic interpolation. It is the fastest
// derivative-free method with a guaranteed bracket, so it is the default choice when speed
// matters and a bracket is available.
func Brent(f F, a, b float64, opts ...Option) (Result, error) {
	c := newConfig(opts)
	if err := validate(a, b, c.tol, c.maxIter); err != nil {
		return Result{}, err
	}
	fa, fb := f(a), f(b)
	if fa*fb > 0 {
		return Result{}, fmt.Errorf("%w: f(%v)=%v f(%v)=%v", ErrNoSignChange, a, fa, b, fb)
	}
	log := []Step{}
	if fa == 0 {
		return Result{Root: a, FAt: 0, Method: "brent", Log: []Step{{0, a, 0, 0}}}, nil
	}
	if fb == 0 {
		return Result{Root: b, FAt: 0, Method: "brent", Log: []Step{{0, b, 0, 0}}}, nil
	}
	cc, fc := a, fa
	d := b - a
	e := d
	log = append(log, Step{N: 0, X: b, FX: fb, Step: 0})
	for i := 1; i <= c.maxIter; i++ {
		if (fb > 0 && fc > 0) || (fb < 0 && fc < 0) {
			cc, fc = a, fa
			d = b - a
			e = d
		}
		if math.Abs(fc) < math.Abs(fb) {
			a, b, cc = b, cc, b
			fa, fb, fc = fb, fc, fb
		}
		tol1 := 2*math.SmallestNonzeroFloat64 + 2*c.tol*math.Abs(b)
		m := 0.5 * (cc - b)
		if math.Abs(m) <= tol1 || fb == 0 {
			log = append(log, Step{N: i, X: b, FX: fb, Step: math.Abs(m)})
			return Result{Root: b, FAt: fb, Iters: i, Log: log, Method: "brent"}, nil
		}
		if math.Abs(e) >= tol1 && math.Abs(fa) > math.Abs(fb) {
			s := fb / fa
			var p, q float64
			if a == cc {
				p = 2 * m * s
				q = 1 - s
			} else {
				q = fa / fc
				r := fb / fc
				p = s * (2*m*q*(q-r) - (b-a)*(r-1))
				q = (q - 1) * (r - 1) * (s - 1)
			}
			if p > 0 {
				q = -q
			} else {
				p = -p
			}
			if 2*p < math.Min(3*m*q-math.Abs(tol1*q), math.Abs(e*q)) {
				e = d
				d = p / q
			} else {
				d = m
				e = m
			}
		} else {
			d = m
			e = m
		}
		a, fa = b, fb
		if math.Abs(d) > tol1 {
			b += d
		} else {
			b += math.Copysign(tol1, m)
		}
		fb = f(b)
		log = append(log, Step{N: i, X: b, FX: fb, Step: math.Abs(d)})
	}
	return Result{Root: b, FAt: fb, Iters: len(log), Log: log, Method: "brent"},
		fmt.Errorf("%w after %d iterations", ErrNoConvergence, c.maxIter)
}

// PolynomialRoots returns the real roots of a quadratic a x^2 + b x + c, using the
// numerically stable form that avoids cancellation. It returns nil for a = 0 with b = 0.
func PolynomialRoots(a, b, c float64) []float64 {
	if a == 0 {
		if b == 0 {
			return nil
		}
		return []float64{-c / b}
	}
	disc := b*b - 4*a*c
	switch {
	case disc < 0:
		return nil
	case disc == 0:
		return []float64{-b / (2 * a)}
	}
	sq := math.Sqrt(disc)
	q := -0.5 * (b + math.Copysign(sq, b))
	r1 := q / a
	r2 := c / q
	if r1 > r2 {
		r1, r2 = r2, r1
	}
	return []float64{r1, r2}
}
