// Verificador independiente de distancia mínima (segunda vía, distinto del buscador en Rust).
//
// Diferencias deliberadas con qtsearch (Rust):
//   - el cuerpo se construye de forma genérica como GF(p)[a]/(polinomio) con tablas log/antilog
//     generadas por potencias del elemento primitivo (no hay tablas escritas a mano);
//   - los vectores son bytes (sin "bitslicing"), la suma usa la tabla de suma del cuerpo;
//   - la enumeración es iterativa (combinaciones lexicográficas + cuentakilómetros de coeficientes);
//   - los conjuntos de información disjuntos se eligen recorriendo las columnas de derecha a izquierda.
//
// Uso: verificador -file matriz.txt -d D [-threads 12]
// Demuestra que no hay palabras no nulas de peso < D (Brouwer–Zimmermann) y busca una de peso D.
package main

import (
	"bufio"
	"flag"
	"fmt"
	"os"
	"strconv"
	"strings"
	"sync"
	"sync/atomic"
	"time"
)

type Field struct {
	q, p     int
	add, mul [][]byte
}

// newField: q=8 -> GF(2)[a]/(a^3+a+1), entero = sum b_i 2^i ; q=9 -> GF(3)[a]/(a^2+a+2), entero = c0 + 3 c1
func newField(q int) *Field {
	var p, e int
	var poly []int // coeficientes de a^e = -(poly[0] + poly[1] a + ...)
	switch q {
	case 8:
		p, e, poly = 2, 3, []int{1, 1, 0}
	case 9:
		p, e, poly = 3, 2, []int{2, 1}
	default:
		panic("q no soportado")
	}
	toVec := func(x int) []int {
		v := make([]int, e)
		for i := 0; i < e; i++ {
			v[i] = x % p
			x /= p
		}
		return v
	}
	toInt := func(v []int) int {
		x := 0
		for i := e - 1; i >= 0; i-- {
			x = x*p + ((v[i]%p)+p)%p
		}
		return x
	}
	f := &Field{q: q, p: p}
	f.add = make([][]byte, q)
	for x := 0; x < q; x++ {
		f.add[x] = make([]byte, q)
		for y := 0; y < q; y++ {
			vx, vy := toVec(x), toVec(y)
			s := make([]int, e)
			for i := range s {
				s[i] = vx[i] + vy[i]
			}
			f.add[x][y] = byte(toInt(s))
		}
	}
	// multiplicación por a: desplazar y reducir
	mulA := func(v []int) []int {
		r := make([]int, e)
		top := v[e-1]
		for i := e - 1; i > 0; i-- {
			r[i] = v[i-1]
		}
		r[0] = 0
		for i := 0; i < e; i++ {
			r[i] -= top * poly[i]
		}
		return r
	}
	// antilog: a^i
	alog := make([]int, q-1)
	cur := toVec(1)
	logt := make([]int, q)
	for i := range logt {
		logt[i] = -1
	}
	for i := 0; i < q-1; i++ {
		x := toInt(cur)
		if logt[x] != -1 {
			panic("el polinomio no es primitivo")
		}
		alog[i] = x
		logt[x] = i
		cur = mulA(cur)
	}
	f.mul = make([][]byte, q)
	for x := 0; x < q; x++ {
		f.mul[x] = make([]byte, q)
		for y := 0; y < q; y++ {
			if x == 0 || y == 0 {
				continue
			}
			f.mul[x][y] = byte(alog[(logt[x]+logt[y])%(q-1)])
		}
	}
	return f
}

func (f *Field) inv(x byte) byte {
	for y := 1; y < f.q; y++ {
		if f.mul[x][y] == 1 {
			return byte(y)
		}
	}
	panic("sin inverso")
}
func (f *Field) neg(x byte) byte {
	for y := 0; y < f.q; y++ {
		if f.add[x][y] == 0 {
			return byte(y)
		}
	}
	panic("sin opuesto")
}

func readMatrix(path string) (int, [][]byte) {
	fh, err := os.Open(path)
	if err != nil {
		panic(err)
	}
	defer fh.Close()
	sc := bufio.NewScanner(fh)
	sc.Buffer(make([]byte, 1<<20), 1<<20)
	q := 0
	var m [][]byte
	for sc.Scan() {
		l := strings.TrimSpace(sc.Text())
		if l == "" {
			continue
		}
		if strings.HasPrefix(l, "#") {
			r := strings.TrimSpace(l[1:])
			if strings.HasPrefix(r, "q=") {
				q, _ = strconv.Atoi(strings.Fields(r[2:])[0])
			}
			continue
		}
		var row []byte
		for _, t := range strings.Fields(l) {
			v, _ := strconv.Atoi(t)
			row = append(row, byte(v))
		}
		m = append(m, row)
	}
	return q, m
}

// eliminación gaussiana con las columnas en el orden dado; devuelve filas reducidas y pivotes
func reduce(f *Field, g [][]byte, order []int) ([][]byte, []int) {
	m := make([][]byte, len(g))
	for i := range g {
		m[i] = append([]byte(nil), g[i]...)
	}
	var piv []int
	r := 0
	for _, c := range order {
		if r == len(m) {
			break
		}
		p := -1
		for i := r; i < len(m); i++ {
			if m[i][c] != 0 {
				p = i
				break
			}
		}
		if p < 0 {
			continue
		}
		m[r], m[p] = m[p], m[r]
		iv := f.inv(m[r][c])
		for j := range m[r] {
			m[r][j] = f.mul[m[r][j]][iv]
		}
		for i := range m {
			if i != r && m[i][c] != 0 {
				t := f.neg(m[i][c])
				for j := range m[i] {
					m[i][j] = f.add[m[i][j]][f.mul[t][m[r][j]]]
				}
			}
		}
		piv = append(piv, c)
		r++
	}
	return m[:r], piv
}

type infoSet struct {
	k, r int
	red  [][][]byte // red[i][c] = c * (fila i en columnas no pivote)
}

func main() {
	file := flag.String("file", "", "matriz")
	D := flag.Int("d", 0, "distancia a demostrar")
	threads := flag.Int("threads", 12, "hilos")
	flag.Parse()
	q, g := readMatrix(*file)
	f := newField(q)
	n, k := len(g[0]), len(g)
	_, pv := reduce(f, g, seq(n))
	if len(pv) != k {
		panic("rango incompleto")
	}
	fmt.Printf("q=%d n=%d k=%d; se quiere demostrar d >= %d\n", q, n, k, *D)
	// conjuntos disjuntos, columnas de derecha a izquierda
	used := make([]bool, n)
	var sets []infoSet
	for {
		var order []int
		for c := n - 1; c >= 0; c-- {
			if !used[c] {
				order = append(order, c)
			}
		}
		if len(order) == 0 {
			break
		}
		for c := n - 1; c >= 0; c-- {
			if used[c] {
				order = append(order, c)
			}
		}
		rows, piv := reduce(f, g, order)
		r := 0
		isP := make([]bool, n)
		for _, c := range piv {
			isP[c] = true
			if !used[c] {
				r++
			}
		}
		if r == 0 {
			break
		}
		for _, c := range piv {
			used[c] = true
		}
		var np []int
		for c := 0; c < n; c++ {
			if !isP[c] {
				np = append(np, c)
			}
		}
		s := infoSet{k: k, r: r, red: make([][][]byte, k)}
		for i := 0; i < k; i++ {
			s.red[i] = make([][]byte, q)
			for c := 0; c < q; c++ {
				v := make([]byte, len(np))
				for j, col := range np {
					v[j] = f.mul[c][rows[i][col]]
				}
				s.red[i][c] = v
			}
		}
		sets = append(sets, s)
	}
	fmt.Printf("conjuntos de información disjuntos: %d, rangos:", len(sets))
	for _, s := range sets {
		fmt.Printf(" %d", s.r)
	}
	fmt.Println()
	var best int64 = int64(n + 1)
	done := make([]int, len(sets))
	t0 := time.Now()
	for t := 1; t <= k; t++ {
		for si := range sets {
			s := &sets[si]
			if t+1-(k-s.r) <= 0 {
				continue
			}
			cnt := enumerate(f, s, t, *threads, &best)
			done[si] = t
			lb := 0
			for i, ss := range sets {
				c := done[i] + 1 - (k - ss.r)
				if c > 0 {
					lb += c
				}
			}
			fmt.Printf("w=%d conjunto %d: %d palabras, mínimo visto %d, cota inferior %d (%.0fs)\n", t, si, cnt, atomic.LoadInt64(&best), lb, time.Since(t0).Seconds())
			if int64(lb) >= atomic.LoadInt64(&best) {
				fmt.Printf("RESULTADO: d = %d exacto (demostrado: ninguna palabra de peso < %d)\n", best, best)
				if *D > 0 {
					if int(best) == *D {
						fmt.Println("COINCIDE con el valor esperado")
					} else {
						fmt.Println("NO COINCIDE con el valor esperado")
					}
				}
				return
			}
		}
	}
}

func seq(n int) []int {
	s := make([]int, n)
	for i := range s {
		s[i] = i
	}
	return s
}

// enumera mensajes de peso exactamente t con primer coeficiente no nulo = 1
func enumerate(f *Field, s *infoSet, t, threads int, best *int64) int64 {
	k := s.k
	L := len(s.red[0][0])
	q := f.q
	// tabla de suma plana indexada por (x<<4 | y), sin comprobación de límites
	var addf [256]byte
	for x := 0; x < q; x++ {
		for y := 0; y < q; y++ {
			addf[x<<4|y] = f.add[x][y]
		}
	}
	var nz [256]byte
	for i := 1; i < 256; i++ {
		nz[i] = 1
	}
	type unit struct{ a, b, cb int }
	var units []unit
	if t <= 2 {
		for i := 0; i < k; i++ {
			units = append(units, unit{i, -1, 0})
		}
	} else {
		for a := 0; a < k; a++ {
			for b := a + 1; b < k; b++ {
				for cb := 1; cb < q; cb++ {
					units = append(units, unit{a, b, cb})
				}
			}
		}
	}
	update := func(w int) {
		for {
			old := atomic.LoadInt64(best)
			if int64(w) >= old || atomic.CompareAndSwapInt64(best, old, int64(w)) {
				return
			}
		}
	}
	sum := func(dst, a, b []byte) {
		for j := 0; j < L; j++ {
			dst[j] = addf[a[j]<<4|b[j]]
		}
	}
	var next int64 = -1
	var total int64
	var wg sync.WaitGroup
	for th := 0; th < threads; th++ {
		wg.Add(1)
		go func() {
			defer wg.Done()
			bufs := make([][]byte, t+1)
			for i := range bufs {
				bufs[i] = make([]byte, L)
			}
			var cnt int64
			// rec: acc = suma de las posiciones ya elegidas; quedan `left` posiciones > start
			var rec func(start, left int, acc []byte)
			rec = func(start, left int, acc []byte) {
				if left == 1 {
					localMin := L + 1
					a := acc[:L]
					for j := start; j < k; j++ {
						for c := 1; c < q; c++ {
							r := s.red[j][c][:L]
							w := 0
							for x := range a {
								w += int(nz[addf[a[x]<<4|r[x]]])
							}
							if w < localMin {
								localMin = w
							}
						}
						cnt += int64(q - 1)
					}
					if int64(localMin+t) < atomic.LoadInt64(best) {
						update(localMin + t)
					}
					return
				}
				nb := bufs[left]
				for j := start; j <= k-left; j++ {
					for c := 1; c < q; c++ {
						sum(nb, acc, s.red[j][c])
						rec(j+1, left-1, nb)
					}
				}
			}
			for {
				u := int(atomic.AddInt64(&next, 1))
				if u >= len(units) {
					break
				}
				un := units[u]
				if t == 1 {
					w := 1
					for _, x := range s.red[un.a][1] {
						if x != 0 {
							w++
						}
					}
					cnt++
					update(w)
					continue
				}
				if t == 2 {
					rec(un.a+1, 1, s.red[un.a][1])
					continue
				}
				acc := make([]byte, L)
				sum(acc, s.red[un.a][1], s.red[un.b][un.cb])
				if k-(un.b+1) < t-2 {
					continue
				}
				rec(un.b+1, t-2, acc)
			}
			atomic.AddInt64(&total, cnt)
		}()
	}
	wg.Wait()
	return total
}
