package main
import ("math"; "testing"; "math/rand")
func TestSqrt2(t *testing.T) {
	f := func(x float64) float64 { return x*x - 2 }
	r, _ := Bisect(f, 0, 2, 1e-12)
	n, _ := Newton(f, func(x float64) float64 { return 2 * x }, 1, 1e-12)
	if math.Abs(r-math.Sqrt2) > 1e-9 || math.Abs(n-math.Sqrt2) > 1e-9 { t.Fatal(r, n) }
}
func TestRandom(t *testing.T) {
	rng := rand.New(rand.NewSource(5))
	for i := 0; i < 500; i++ {
		c := rng.Float64()*100 + 1
		r, err := Bisect(func(x float64) float64 { return x*x - c }, 0, 101, 1e-10)
		if err != nil || math.Abs(r*r-c) > 1e-6 { t.Fatal(c, r) }
	}
	if _, err := Bisect(func(x float64) float64 { return x*x + 1 }, -1, 1, 1e-9); err == nil { t.Fatal("expected error") }
}
