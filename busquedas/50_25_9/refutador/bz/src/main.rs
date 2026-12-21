// Refutador: distancia mínima de códigos lineales sobre GF(9), escrito desde cero.
// GF(9) = GF(3)[a]/(a^2+a+2); entero e = c0 + 3*c1 representa c0 + c1*a.
// Método: Brouwer–Zimmermann con conjuntos de información disjuntos elegidos
// tras una permutación aleatoria de columnas (semilla configurable), aritmética
// GF(3) "bitsliced" (dos planos one-hot por trit).
//
// Modos:
//   bz <matriz> [--seed S] [--threads T] [--stop-below T]
//   brute <matriz>            (exhaustivo, solo k pequeño)
//   rank <matriz>
//   member <matriz> <palabra como enteros separados por comas>
//   controls                  (controles internos: RS y códigos aleatorios, bz vs exhaustivo)

use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::Instant;

// ---------------- GF(9) ----------------
fn gadd(x: u8, y: u8) -> u8 {
    let (a0, a1, b0, b1) = (x % 3, x / 3, y % 3, y / 3);
    (a0 + b0) % 3 + 3 * ((a1 + b1) % 3)
}
fn gmul(x: u8, y: u8) -> u8 {
    let (a0, a1, b0, b1) = ((x % 3) as u32, (x / 3) as u32, (y % 3) as u32, (y / 3) as u32);
    // a^2 = -a - 2 = 2a + 1 (mod 3)
    let c0 = a0 * b0 + a1 * b1; // a1*b1*a^2 aporta 1*a1b1 al término constante
    let c1 = a0 * b1 + a1 * b0 + 2 * a1 * b1;
    ((c0 % 3) + 3 * (c1 % 3)) as u8
}
fn gneg(x: u8) -> u8 {
    (3 - x % 3) % 3 + 3 * ((3 - x / 3) % 3)
}
fn ginv(x: u8) -> u8 {
    (1..9).find(|&y| gmul(x, y) == 1).expect("sin inverso: no es cuerpo")
}
fn check_field() {
    // a^2 + a + 2 = 0 con a = 3
    let a = 3u8;
    assert_eq!(gadd(gadd(gmul(a, a), a), 2), 0, "a no es raíz");
    // x^2+x+2 sin raíces en GF(3) => irreducible (grado 2)
    for x in 0..3u8 {
        assert_ne!(gadd(gadd(gmul(x, x), x), 2), 0, "reducible");
    }
    // axiomas de cuerpo por fuerza bruta
    for x in 0..9u8 {
        for y in 0..9u8 {
            assert_eq!(gmul(x, y), gmul(y, x));
            for z in 0..9u8 {
                assert_eq!(gmul(x, gadd(y, z)), gadd(gmul(x, y), gmul(x, z)));
                assert_eq!(gmul(gmul(x, y), z), gmul(x, gmul(y, z)));
            }
        }
        if x != 0 {
            ginv(x);
        }
    }
    // grupo multiplicativo cíclico de orden 8 (existe elemento de orden 8)
    let prim = (1..9u8).any(|g| {
        let mut p = 1u8;
        let mut ord = 0;
        loop {
            p = gmul(p, g);
            ord += 1;
            if p == 1 {
                break;
            }
        }
        ord == 8
    });
    assert!(prim);
}

// ---------------- matrices ----------------
fn read_matrix(path: &str) -> Vec<Vec<u8>> {
    let s = std::fs::read_to_string(path).expect("no se puede leer la matriz");
    let mut m = Vec::new();
    for line in s.lines() {
        let l = line.trim();
        if l.is_empty() || l.starts_with('#') {
            continue;
        }
        let row: Vec<u8> = l.split_whitespace().map(|t| t.parse::<u8>().unwrap()).collect();
        assert!(row.iter().all(|&e| e < 9));
        m.push(row);
    }
    let n = m[0].len();
    assert!(m.iter().all(|r| r.len() == n));
    m
}

/// Eliminación gaussiana recorriendo las columnas en el orden dado.
/// Devuelve (columnas pivote, filas reducidas: sistemáticas en los pivotes).
fn rref(g: &[Vec<u8>], order: &[usize]) -> (Vec<usize>, Vec<Vec<u8>>) {
    let mut m: Vec<Vec<u8>> = g.to_vec();
    let rows = m.len();
    let mut piv = Vec::new();
    let mut r = 0;
    for &c in order {
        if r == rows {
            break;
        }
        let Some(p) = (r..rows).find(|&i| m[i][c] != 0) else { continue };
        m.swap(r, p);
        let inv = ginv(m[r][c]);
        for e in m[r].iter_mut() {
            *e = gmul(*e, inv);
        }
        for i in 0..rows {
            if i != r && m[i][c] != 0 {
                let f = gneg(m[i][c]);
                let pr = m[r].clone();
                for (e, &q) in m[i].iter_mut().zip(pr.iter()) {
                    *e = gadd(*e, gmul(f, q));
                }
            }
        }
        piv.push(c);
        r += 1;
    }
    m.truncate(r);
    (piv, m)
}
fn rank(g: &[Vec<u8>]) -> usize {
    let order: Vec<usize> = (0..g[0].len()).collect();
    rref(g, &order).0.len()
}
fn is_member(g: &[Vec<u8>], w: &[u8]) -> bool {
    let mut h = g.to_vec();
    h.push(w.to_vec());
    rank(&h) == rank(g)
}

// ---------------- bitslice GF(3) ----------------
#[derive(Clone, Copy, Default)]
struct V {
    l: u64, // trit == 1
    h: u64, // trit == 2
}
#[inline(always)]
fn vadd(x: V, y: V) -> V {
    // Kawahara et al.: 0=(0,0) 1=(h0,l1) 2=(h1,l0)
    let t = (x.l | y.h) ^ (x.h | y.l);
    V { l: (x.h | y.h) ^ t, h: (x.l | y.l) ^ t }
}
#[inline(always)]
fn vwt(x: V) -> u32 {
    let nz = x.l | x.h;
    ((nz | (nz >> 32)) & 0xFFFF_FFFF).count_ones()
}
fn to_v(vals: &[u8]) -> V {
    assert!(vals.len() <= 32);
    let mut v = V::default();
    for (p, &e) in vals.iter().enumerate() {
        for (tr, sh) in [(e % 3, p), (e / 3, p + 32)] {
            if tr == 1 {
                v.l |= 1 << sh;
            } else if tr == 2 {
                v.h |= 1 << sh;
            }
        }
    }
    v
}
fn check_bitslice() {
    for x in 0..9u8 {
        for y in 0..9u8 {
            let s = vadd(to_v(&[x]), to_v(&[y]));
            let e = to_v(&[gadd(x, y)]);
            assert!(s.l == e.l && s.h == e.h, "bitslice mal");
            assert_eq!(vwt(to_v(&[x])), (x != 0) as u32);
        }
    }
}

// ---------------- Brouwer–Zimmermann ----------------
struct InfoSet {
    m: Vec<Vec<u8>>,     // k x n sistemática en piv
    mult: Vec<[V; 8]>,   // mult[t][c-1] = c * (fila t en redundancia)
}

struct Best {
    w: usize,
    word: Vec<u8>,
}

fn xorshift(s: &mut u64) -> u64 {
    *s ^= *s << 13;
    *s ^= *s >> 7;
    *s ^= *s << 17;
    *s
}

fn binom(n: usize, k: usize) -> f64 {
    if k > n {
        return 0.0;
    }
    let mut r = 1.0;
    for i in 0..k {
        r = r * (n - i) as f64 / (i + 1) as f64;
    }
    r
}

#[allow(clippy::too_many_arguments)]
fn dfs(
    is: &InfoSet, k: usize, w: usize, acc: V, start: usize, rem: usize,
    path: &mut Vec<(usize, u8)>, local: &mut usize, best: &Mutex<Best>, gbest: &AtomicUsize,
) {
    if rem == 0 {
        let tot = w + vwt(acc) as usize;
        if tot < *local {
            *local = gbest.load(Ordering::Relaxed);
            if tot < *local {
                let mut b = best.lock().unwrap();
                if tot < b.w {
                    let n = is.m[0].len();
                    let mut word = vec![0u8; n];
                    for &(t, c) in path.iter() {
                        for j in 0..n {
                            word[j] = gadd(word[j], gmul(c, is.m[t][j]));
                        }
                    }
                    let real = word.iter().filter(|&&e| e != 0).count();
                    assert_eq!(real, tot, "peso inconsistente");
                    b.w = tot;
                    b.word = word;
                    gbest.store(tot, Ordering::Relaxed);
                }
                *local = b.w;
            }
        }
        return;
    }
    if rem == 1 {
        for i in start..k {
            for c in 0..8 {
                let v = vadd(acc, is.mult[i][c]);
                let tot = w + vwt(v) as usize;
                if tot < *local {
                    path.push((i, c as u8 + 1));
                    dfs(is, k, w, v, i + 1, 0, path, local, best, gbest);
                    path.pop();
                }
            }
        }
        return;
    }
    for i in start..=(k - rem) {
        for c in 0..8 {
            path.push((i, c as u8 + 1));
            dfs(is, k, w, vadd(acc, is.mult[i][c]), i + 1, rem - 1, path, local, best, gbest);
            path.pop();
        }
    }
}

fn enumerate_level(is: &InfoSet, k: usize, w: usize, threads: usize, best: &Mutex<Best>, gbest: &AtomicUsize) {
    // tareas: prefijos de p = min(w,3) filas crecientes; la primera fila con coeficiente 1
    let p = w.min(3);
    let mut tasks: Vec<Vec<usize>> = Vec::new();
    let mut cur = Vec::new();
    fn gen(start: usize, k: usize, p: usize, w: usize, cur: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
        if cur.len() == p {
            out.push(cur.clone());
            return;
        }
        // deja sitio para las w - p filas restantes
        let need = w - cur.len();
        for i in start..=(k - need) {
            cur.push(i);
            gen(i + 1, k, p, w, cur, out);
            cur.pop();
        }
    }
    gen(0, k, p, w, &mut cur, &mut tasks);
    let next = AtomicUsize::new(0);
    std::thread::scope(|s| {
        for _ in 0..threads {
            s.spawn(|| {
                let mut path = Vec::with_capacity(32);
                loop {
                    let ti = next.fetch_add(1, Ordering::Relaxed);
                    if ti >= tasks.len() {
                        break;
                    }
                    let pre = &tasks[ti];
                    let ncoef = 8usize.pow((p - 1) as u32);
                    for ci in 0..ncoef {
                        let mut acc = is.mult[pre[0]][0]; // coeficiente 1
                        path.clear();
                        path.push((pre[0], 1u8));
                        let mut x = ci;
                        for &r in &pre[1..] {
                            let c = x % 8;
                            x /= 8;
                            acc = vadd(acc, is.mult[r][c]);
                            path.push((r, c as u8 + 1));
                        }
                        let mut local = gbest.load(Ordering::Relaxed);
                        dfs(is, k, w, acc, pre[p - 1] + 1, w - p, &mut path, &mut local, best, gbest);
                    }
                }
            });
        }
    });
}

/// Devuelve (d, palabra, exacto). Si stop_below=Some(T) se para al encontrar peso < T.
fn bz(g: &[Vec<u8>], seed: u64, threads: usize, stop_below: Option<usize>, verbose: bool) -> (usize, Vec<u8>, bool) {
    let k = g.len();
    let n = g[0].len();
    assert_eq!(rank(g), k, "la matriz no tiene rango completo");
    assert!(n - k <= 32);
    let mut perm: Vec<usize> = (0..n).collect();
    let mut s = seed.wrapping_mul(0x9E3779B97F4A7C15) | 1;
    for i in (1..n).rev() {
        let j = (xorshift(&mut s) % (i as u64 + 1)) as usize;
        perm.swap(i, j);
    }
    let mut remaining = perm.clone();
    let mut sets: Vec<InfoSet> = Vec::new();
    loop {
        let (piv, m) = rref(g, &remaining);
        if piv.len() < k {
            break;
        }
        let red: Vec<usize> = (0..n).filter(|c| !piv.contains(c)).collect();
        // ordenar filas para que la fila t tenga su 1 en piv[t] (ya es así por construcción)
        let mult = (0..k)
            .map(|t| {
                let mut arr = [V::default(); 8];
                for c in 1..9u8 {
                    let vals: Vec<u8> = red.iter().map(|&j| gmul(c, m[t][j])).collect();
                    arr[c as usize - 1] = to_v(&vals);
                }
                arr
            })
            .collect();
        if verbose {
            let mut ps = piv.clone();
            ps.sort();
            println!("conjunto de información {}: columnas (base 1) {:?}", sets.len(), ps.iter().map(|c| c + 1).collect::<Vec<_>>());
        }
        sets.push(InfoSet { m, mult });
        remaining.retain(|c| !piv.contains(c));
    }
    let msets = sets.len();
    assert!(msets >= 1);
    if verbose {
        println!("semilla {seed}: {msets} conjuntos de información disjuntos; columnas sobrantes {}", remaining.len());
    }
    let best = Mutex::new(Best { w: n + 1, word: vec![] });
    let gbest = AtomicUsize::new(n + 1);
    let t0 = Instant::now();
    for w in 1..=k {
        for j in 0..msets {
            enumerate_level(&sets[j], k, w, threads, &best, &gbest);
            let lb = (j + 1) * (w + 1) + (msets - 1 - j) * w;
            let ub = best.lock().unwrap().w;
            if verbose {
                println!(
                    "w={w} conjunto {j}: {:.0} combinaciones, UB={ub} LB={lb} ({:.1}s)",
                    binom(k, w) * 8f64.powi(w as i32 - 1),
                    t0.elapsed().as_secs_f64()
                );
            }
            if let Some(tb) = stop_below {
                if ub < tb {
                    let b = best.lock().unwrap();
                    return (b.w, b.word.clone(), false);
                }
            }
            if lb >= ub {
                let b = best.lock().unwrap();
                return (b.w, b.word.clone(), true);
            }
        }
    }
    let b = best.lock().unwrap();
    (b.w, b.word.clone(), true)
}

fn brute(g: &[Vec<u8>]) -> (usize, Vec<u64>) {
    let k = g.len();
    let n = g[0].len();
    assert!(k <= 8);
    let total = 9usize.pow(k as u32);
    let mut dist = vec![0u64; n + 1];
    let mut dmin = n + 1;
    for idx in 1..total {
        let mut x = idx;
        let mut word = vec![0u8; n];
        for r in 0..k {
            let c = (x % 9) as u8;
            x /= 9;
            if c != 0 {
                for j in 0..n {
                    word[j] = gadd(word[j], gmul(c, g[r][j]));
                }
            }
        }
        let wt = word.iter().filter(|&&e| e != 0).count();
        dist[wt] += 1;
        dmin = dmin.min(wt);
    }
    (dmin, dist)
}

fn controls() {
    let mut ok = true;
    // (1) Reed–Solomon [9,k,10-k] evaluando x^i en los 9 elementos
    for k in [3usize, 4, 5] {
        let g: Vec<Vec<u8>> = (0..k)
            .map(|i| (0..9u8).map(|x| (0..i).fold(1u8, |p, _| gmul(p, x))).collect())
            .collect();
        let (db, _) = brute(&g);
        let mut res = vec![];
        for seed in 1..=3 {
            res.push(bz(&g, seed, 4, None, false).0);
        }
        let good = db == 10 - k && res.iter().all(|&d| d == db);
        ok &= good;
        println!("RS [9,{k}] esperado d={} exhaustivo={db} bz(semillas 1..3)={res:?} -> {}", 10 - k, if good { "OK" } else { "FALLO" });
    }
    // (2) códigos aleatorios [n,k] comparados con exhaustivo
    let mut s = 12345u64;
    for (n, k) in [(14usize, 5usize), (16, 6), (20, 6), (18, 7), (30, 6), (24, 8)] {
        for _rep in 0..3 {
            let g: Vec<Vec<u8>> = loop {
                let g: Vec<Vec<u8>> = (0..k).map(|_| (0..n).map(|_| (xorshift(&mut s) % 9) as u8).collect()).collect();
                if rank(&g) == k {
                    break g;
                }
            };
            let (db, _) = brute(&g);
            let (d1, w1, _) = bz(&g, 7, 4, None, false);
            let (d2, _, _) = bz(&g, 99, 4, None, false);
            let wok = is_member(&g, &w1) && w1.iter().filter(|&&e| e != 0).count() == d1;
            let good = db == d1 && d1 == d2 && wok;
            ok &= good;
            println!("aleatorio [{n},{k}] exhaustivo={db} bz7={d1} bz99={d2} testigo_ok={wok} -> {}", if good { "OK" } else { "FALLO" });
        }
    }
    println!("CONTROLES: {}", if ok { "TODOS OK" } else { "HAY FALLOS" });
}

fn main() {
    check_field();
    check_bitslice();
    let args: Vec<String> = std::env::args().collect();
    let get = |name: &str| args.iter().position(|a| a == name).map(|i| args[i + 1].clone());
    match args.get(1).map(|s| s.as_str()) {
        Some("controls") => controls(),
        Some("rank") => {
            let g = read_matrix(&args[2]);
            println!("filas={} n={} rango={}", g.len(), g[0].len(), rank(&g));
        }
        Some("member") => {
            let g = read_matrix(&args[2]);
            let w: Vec<u8> = args[3].split(',').map(|t| t.trim().parse().unwrap()).collect();
            println!("peso={} pertenece={}", w.iter().filter(|&&e| e != 0).count(), is_member(&g, &w));
        }
        Some("brute") => {
            let g = read_matrix(&args[2]);
            let (d, dist) = brute(&g);
            println!("d={d} distribución={dist:?}");
        }
        Some("bz") => {
            let g = read_matrix(&args[2]);
            let seed: u64 = get("--seed").map(|s| s.parse().unwrap()).unwrap_or(1);
            let threads: usize = get("--threads").map(|s| s.parse().unwrap()).unwrap_or(4);
            let stop: Option<usize> = get("--stop-below").map(|s| s.parse().unwrap());
            println!("matriz {} : filas={} n={} rango={}", args[2], g.len(), g[0].len(), rank(&g));
            let t0 = Instant::now();
            let (d, word, exact) = bz(&g, seed, threads, stop, true);
            let wt = word.iter().filter(|&&e| e != 0).count();
            println!(
                "RESULTADO: d{}{d} ({}), {:.1}s",
                if exact { "=" } else { "<=" },
                if exact { "exacto" } else { "parada temprana" },
                t0.elapsed().as_secs_f64()
            );
            println!("testigo (peso {wt}, pertenece={}): {}", is_member(&g, &word), word.iter().map(|e| e.to_string()).collect::<Vec<_>>().join(" "));
        }
        _ => eprintln!("uso: bz_refutador controls|rank|member|brute|bz ..."),
    }
}
