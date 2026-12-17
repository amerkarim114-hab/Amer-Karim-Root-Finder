<!-- ak-author -->
<p align="center">
  <a href="https://eng-amer-karim.vercel.app"><img src="author.png" width="88" height="88" alt="Eng. Amer Karim"></a><br>
  <a href="https://eng-amer-karim.vercel.app"><b>Eng. Amer Karim</b> — Senior 2027 · One Day or Day One</a>
</p>

---

# Amer Karim Root Finder

Solving `f(x) = 0` for one variable, in Go, for physics and engineering work: the eccentric anomaly in Kepler's equation, an equilibrium position, the time when a projectile passes a height. Five methods, each returning its full iteration log so the convergence is visible instead of claimed.

[![CI](https://github.com/amerkarim114-hab/Amer-Karim-Root-Finder/actions/workflows/ci.yml/badge.svg)](https://github.com/amerkarim114-hab/Amer-Karim-Root-Finder/actions/workflows/ci.yml)

**Live demo:** https://amerkarim114-hab.github.io/Amer-Karim-Root-Finder/ - the error after every iteration for three methods on the same cubic, plotted from the command's log.

## Methods

| Function | Needs | Converges | Safe against a bad start |
|---|---|---|---|
| `Bisection(f, a, b)` | a sign change on [a, b] | always, slowly (linear) | yes |
| `Newton(f, df, x0)` | the derivative | fast (quadratic near a simple root) | no, can leave the interval |
| `NewtonNumeric(f, x0)` | nothing but f | fast | no |
| `Secant(f, x0, x1)` | two starting points | superlinear | no |
| `Hybrid(f, a, b)` | a sign change | bracket kept, secant step inside it | yes |
| `Brent(f, a, b)` | a sign change | fastest derivative-free with a bracket | yes |

Options: `WithTolerance(tol)` (default 1e-12) and `WithMaxIterations(n)` (default 200).

Every result carries `Root`, `FAt`, `Iters`, `Method` and `Log []Step`, where each step has its iteration number, x, f(x) and the size of the step taken.

Errors are typed and specific: `ErrNoSignChange`, `ErrBadInterval`, `ErrBadTolerance`, `ErrNoConvergence`, `ErrZeroDerivative`. A solver that cannot proceed says why instead of returning a number that looks like an answer.

`PolynomialRoots(a, b, c)` solves a quadratic in the numerically stable form that avoids cancellation, and returns nil when there is no real root.

## Command

```bash
go build -o rootfind ./cmd/rootfind
./rootfind -f cubic -a 2 -b 3 -method brent
```

```
problem cubic, method brent, tolerance 1e-12
  iter                    x           f(x)         step
     1         2.210526315789    1.343e+00    1.895e-01
     ...
     7         2.094551481542    3.553e-15    2.095e-12
root 2.094551481542327
f(root) 3.553e-15
iterations 7
exact 2.094551481542327
error 4.441e-16
```

On the same cubic, at the same tolerance: bisection needs 40 iterations, the hybrid 8, Brent 7. The hybrid takes its secant step through the last two iterates and only accepts it when it stays inside the bracket, so it keeps bisection's guarantee without bisection's iteration count.

Problems available: `sqrt2`, `cosx`, `cubic` (x^3 - 2x - 5), `sin`, `exp2`, `kepler`. The Kepler case solves `E - e sin E = M`, so `-ecc 0.5 -mean 1.0` gives `E = 1.498701133517140` (residual about 1e-14), the same value to about 1e-12 that the C++ Kepler solver in this account returns, `1.4987011335178655`.

## Use as a library

```go
import rf "github.com/amerkarim114-hab/Amer-Karim-Root-Finder"

// Kepler's equation for e = 0.5, M = 1 rad.
res, err := rf.Brent(func(E float64) float64 { return E - 0.5*math.Sin(E) - 1 }, 0, math.Pi,
    rf.WithTolerance(1e-14))
// res.Root = 1.49870113351714, res.Iters = 8
```

## Tests

```bash
go test ./...
go vet ./...
```

The suite covers: bisection on x^2 - 2 to 1e-10 with a non-growing step; Newton converging in a handful of iterations with the error shrinking every step; the numeric derivative agreeing with the analytic one to 1e-9; the secant method on cos x = x; the hybrid surviving a start where Newton stalls and never leaving its bracket; Brent beating bisection in iteration count on the same root; four known roots each solved by three methods; a root exactly at an endpoint; `ErrNoSignChange` for a function with no root; every bad-argument path; the iteration limit being reported rather than hidden; the hybrid being strictly faster than bisection with an error that never grows from step to step; and the quadratic solver including the large-coefficient case where the naive formula loses the small root.

## CI

`.github/workflows/ci.yml` runs on every push and pull request: gofmt, vet, the tests, a build and three smoke runs, on Go 1.21, 1.22 and 1.23.

## Regenerating the demo data

`index.html` reads its numbers from an inline JSON block, and that block is written by a script that runs the real command:

```bash
python3 tools/gen_demo.py --index index.html
```

It runs `rootfind` for bisection, hybrid and Brent on the same cubic, parses the printed iteration log and rewrites both `demo_data.json` and the data block in `index.html`. No value on the page is typed by hand.

## Licence

MIT. See [LICENSE](LICENSE).
