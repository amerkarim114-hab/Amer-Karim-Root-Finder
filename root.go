// Amer Karim Root Finder: bisection and Newton for f(x)=0.
package main

import ("fmt"; "math")

func Bisect(f func(float64) float64, a, b, tol float64) (float64, error) {
	if f(a)*f(b) > 0 { return 0, fmt.Errorf("no sign change") }
	for i := 0; i < 200 && b-a > tol; i++ {
		m := (a + b) / 2
		if f(a)*f(m) <= 0 { b = m } else { a = m }
	}
	return (a + b) / 2, nil
}
func Newton(f, df func(float64) float64, x, tol float64) (float64, error) {
	for i := 0; i < 100; i++ {
		d := df(x)
		if d == 0 { return 0, fmt.Errorf("zero derivative") }
		n := x - f(x)/d
		if math.Abs(n-x) < tol { return n, nil }
		x = n
	}
	return 0, fmt.Errorf("no convergence")
}
func main() {
	// Example: time for a ball thrown up at 20 m/s to be at 15 m (g=9.8): 15 = 20t - 4.9t^2
	f := func(t float64) float64 { return 20*t - 4.9*t*t - 15 }
	r, _ := Bisect(f, 0, 2, 1e-9)
	fmt.Printf("t = %.6f s\n", r)
}
