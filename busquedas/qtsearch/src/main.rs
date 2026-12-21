mod code;
mod gf;
mod search;
use code::*;
use gf::*;
use std::collections::HashMap;
use std::io::Write;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Arc, Mutex};

pub fn arg(args: &[String], name: &str, def: &str) -> String {
    let key = format!("--{}", name);
    args.iter()
        .position(|a| *a == key)
        .map(|i| args[i + 1].clone())
        .unwrap_or_else(|| def.to_string())
}

fn read_matrix(path: &str) -> (usize, Mat) {
    let txt = std::fs::read_to_string(path).expect("no se puede leer la matriz");
    let mut q = 0;
    let mut m = Vec::new();
    for line in txt.lines() {
        let l = line.trim();
        if l.is_empty() {
            continue;
        }
        if let Some(rest) = l.strip_prefix('#') {
            if let Some(v) = rest.trim().strip_prefix("q=") {
                q = v.trim().split_whitespace().next().unwrap().parse().unwrap();
            }
            continue;
        }
        m.push(l.split_whitespace().map(|x| x.parse::<u8>().unwrap()).collect::<Vec<u8>>());
    }
    (q, m)
}

pub fn write_matrix(path: &std::path::Path, q: usize, g: &Mat, header: &str) {
    let mut s = String::new();
    s.push_str(&format!("# q={}\n", q));
    if q == 8 {
        s.push_str("# GF(8)=GF(2)[a]/(a^3+a+1); entero b0+2b1+4b2 = b0+b1*a+b2*a^2\n");
    } else {
        s.push_str("# GF(9)=GF(3)[a]/(a^2+a+2); entero c0+3c1 = c0+c1*a\n");
    }
    for l in header.lines() {
        s.push_str(&format!("# {}\n", l));
    }
    for row in g {
        let r: Vec<String> = row.iter().map(|x| x.to_string()).collect();
        s.push_str(&r.join(" "));
        s.push('\n');
    }
    std::fs::write(path, s).unwrap();
}

pub fn load_table(path: &str) -> HashMap<(usize, usize, usize), (u32, u32)> {
    let mut t = HashMap::new();
    let txt = std::fs::read_to_string(path).expect("tabla");
    for line in txt.lines().skip(1) {
        let f: Vec<&str> = line.split(',').collect();
        if f[0] != "lineal" {
            continue;
        }
        let q: usize = f[1].parse().unwrap();
        let n: usize = f[2].parse().unwrap();
        let k: usize = f[3].parse().unwrap();
        let lo: u32 = f[4].parse().unwrap();
        let up: u32 = f[5].parse().unwrap();
        t.insert((q, n, k), (lo, up));
    }
    t
}

/// Bloque "twistulante" m x m de f módulo x^m - lambda: fila i = x^i f(x).
fn twistulant(f: &Field, poly: &[u8], lambda: u8) -> Mat {
    let m = poly.len();
    let mut rows = vec![poly.to_vec()];
    for i in 1..m {
        let prev = &rows[i - 1];
        let mut r = vec![0u8; m];
        r[0] = f.m(lambda, prev[m - 1]);
        r[1..m].copy_from_slice(&prev[0..m - 1]);
        rows.push(r);
    }
    rows
}

/// Código QT de un generador con g=1 y f_1 = 1: G = [I | T(f_2) | ... | T(f_l)].
fn qt_code(f: &Field, polys: &[Vec<u8>], lambda: u8) -> Mat {
    let m = polys[0].len();
    let mut g: Mat = (0..m)
        .map(|i| {
            let mut r = vec![0u8; m];
            r[i] = 1;
            r
        })
        .collect();
    for p in polys {
        let t = twistulant(f, p, lambda);
        for i in 0..m {
            g[i].extend_from_slice(&t[i]);
        }
    }
    g
}

fn selftest() {
    let mut ok = true;
    let mut fail = |msg: String| {
        eprintln!("FALLO: {}", msg);
        ok = false;
    };
    for &q in &[8usize, 9] {
        let f = Field::new(q);
        // axiomas de cuerpo
        for x in 0..q as u8 {
            for y in 0..q as u8 {
                for z in 0..q as u8 {
                    if f.m(x, f.a(y, z)) != f.a(f.m(x, y), f.m(x, z)) {
                        fail(format!("q={} distributiva", q));
                    }
                    if f.m(x, f.m(y, z)) != f.m(f.m(x, y), z) {
                        fail(format!("q={} asociativa", q));
                    }
                }
            }
            if x != 0 && f.m(x, f.inv[x as usize]) != 1 {
                fail(format!("q={} inverso", q));
            }
        }
        // primitivo
        let mut p = 1u8;
        let mut ord = 0;
        loop {
            p = f.m(p, f.prim);
            ord += 1;
            if p == 1 {
                break;
            }
        }
        if ord != q - 1 {
            fail(format!("q={} elemento a no primitivo (orden {})", q, ord));
        }
        // suma bitsliced = suma por tablas
        let mut rng = Rng(12345 + q as u64);
        for _ in 0..2000 {
            let a: Vec<u8> = (0..100).map(|_| rng.below(q) as u8).collect();
            let b: Vec<u8> = (0..100).map(|_| rng.below(q) as u8).collect();
            let s: Vec<u8> = a.iter().zip(&b).map(|(x, y)| f.a(*x, *y)).collect();
            let (va, vb) = (to_bv(q, &a), to_bv(q, &b));
            let vs = if q == 8 { Ch2::addv(&va, &vb) } else { Ch3::addv(&va, &vb) };
            if from_bv(q, &vs, 100) != s {
                fail(format!("q={} suma bitsliced", q));
                break;
            }
            if wt(&vs) as usize != s.iter().filter(|&&x| x != 0).count() {
                fail(format!("q={} peso bitsliced", q));
                break;
            }
        }
        // Reed–Solomon extendido [q+1, k, q+2-k] (control positivo, MDS)
        for k in 2..=6 {
            let pts: Vec<u8> = (0..q as u8).collect();
            let mut g: Mat = (0..k)
                .map(|i| {
                    let mut r: Vec<u8> = pts
                        .iter()
                        .map(|&x| {
                            let mut v = 1u8;
                            for _ in 0..i {
                                v = f.m(v, x);
                            }
                            v
                        })
                        .collect();
                    r.push(if i == k - 1 { 1 } else { 0 }); // punto del infinito
                    r
                })
                .collect();
            // mezclar filas para no partir de la forma sistemática
            for _ in 0..20 {
                let (i, j) = (rng.below(k), rng.below(k));
                if i != j {
                    let c = 1 + rng.below(q - 1) as u8;
                    for t in 0..g[0].len() {
                        let v = f.m(c, g[j][t]);
                        g[i][t] = f.a(g[i][t], v);
                    }
                }
            }
            let want = (q + 2 - k) as u32;
            let r = min_distance(&f, &g, 4, 0, 7, false);
            if r.d != want || !r.exact {
                fail(format!("RS ext q={} k={}: BZ={} esperado {}", q, k, r.d, want));
            } else {
                eprintln!("ok  RS extendido [{},{},{}]_{} -> BZ d={}", q + 1, k, want, q, r.d);
            }
        }
        // códigos aleatorios: BZ (varias permutaciones e hilos) contra fuerza bruta
        let mut ncases = 0;
        for trial in 0..60 {
            let k = 2 + rng.below(4); // 2..5
            let n = k + 3 + rng.below(22);
            let g: Mat = (0..k).map(|_| (0..n).map(|_| rng.below(q) as u8).collect()).collect();
            if rank(&f, &g) < k {
                continue;
            }
            let bf = brute_distance(&f, &g);
            let r = min_distance(&f, &g, 1 + trial % 4, 0, trial as u64 + 1, false);
            if r.d != bf || !r.exact {
                fail(format!("aleatorio q={} [{},{}]: BZ={} fuerza bruta={}", q, n, k, r.d, bf));
            }
            let w = r.word.clone().unwrap();
            let ww = w.iter().filter(|&&x| x != 0).count() as u32;
            if ww != r.d || !in_code(&f, &g, &w) {
                fail(format!("testigo incorrecto q={} [{},{}]", q, n, k));
            }
            let sv = sieve(&f, &g, &mut rng, 20, 2, 0);
            if sv < bf {
                fail(format!("criba por debajo de d: q={} {} < {}", q, sv, bf));
            }
            ncases += 1;
        }
        eprintln!("ok  {} códigos aleatorios q={} : BZ == fuerza bruta, testigos válidos", ncases, q);
        // control negativo: código bueno + palabra de peso bajo plantada
        for _ in 0..20 {
            let k = 6;
            let n = 30;
            let mut g: Mat = (0..k).map(|_| (0..n).map(|_| rng.below(q) as u8).collect()).collect();
            let mut low = vec![0u8; n];
            for _ in 0..4 {
                low[rng.below(n)] = 1 + rng.below(q - 1) as u8;
            }
            if low.iter().all(|&x| x == 0) {
                continue;
            }
            g[0] = low.clone();
            // mezclar
            for i in 1..k {
                let c = 1 + rng.below(q - 1) as u8;
                for t in 0..n {
                    let v = f.m(c, g[0][t]);
                    g[i][t] = f.a(g[i][t], v);
                }
            }
            if rank(&f, &g) < k {
                continue;
            }
            let lw = low.iter().filter(|&&x| x != 0).count() as u32;
            let r = min_distance(&f, &g, 2, 0, 99, false);
            if r.d > lw {
                fail(format!("negativo: BZ={} no ve palabra de peso {}", r.d, lw));
            }
            let s = sieve(&f, &g, &mut rng, 30, 2, lw + 1);
            if s > lw {
                fail(format!("negativo: criba {} no ve palabra de peso {}", s, lw));
            }
        }
        eprintln!("ok  control negativo q={}: palabra plantada de peso <=4 detectada por BZ y criba", q);
    }
    // el constructor QT da la dimensión correcta y el código es invariante por el desplazamiento twist en cada bloque
    for &q in &[8usize, 9] {
        let f = Field::new(q);
        let mut rng = Rng(4242 + q as u64);
        for m in [10usize, 12, 15, 20, 21, 24] {
            for lam in 1..q as u8 {
                let facs = search::factor_xm(&f, m, lam);
                // el producto de los factores es x^m - lambda
                let mut prod = vec![1u8];
                for fc in &facs { prod = search::pmul(&f, &prod, fc); }
                let mut xm = vec![0u8; m + 1];
                xm[0] = f.neg[lam as usize];
                xm[m] = 1;
                if prod != xm { fail(format!("factorización x^{}-{} q={}", m, lam, q)); }
                let mut hm = std::collections::HashMap::new();
                hm.insert(lam, facs.clone());
                for gdeg in [0usize, 1, 2, 3] {
                    let sp = search::Spec { q, l: 2, m, gdeg, ext: 0, punct: 0, short: 0 };
                    let Some((g, _)) = search::build(&f, &sp, &mut rng, &lam.to_string(), &hm) else { continue };
                    if g.len() != m - gdeg || rank(&f, &g) != m - gdeg { fail(format!("dimensión QT q={} m={} gdeg={}", q, m, gdeg)); }
                    for row in &g {
                        let mut sh = vec![0u8; 2 * m];
                        for b in 0..2 {
                            sh[b * m] = f.m(lam, row[b * m + m - 1]);
                            for j in 1..m { sh[b * m + j] = row[b * m + j - 1]; }
                        }
                        if !in_code(&f, &g, &sh) { fail(format!("QT no invariante q={} m={} lam={} gdeg={}", q, m, lam, gdeg)); break; }
                    }
                }
            }
        }
        eprintln!("ok  constructor QT q={}: factorización, dimensión e invariancia por desplazamiento twist", q);
    }
    if ok {
        println!("SELFTEST OK");
    } else {
        println!("SELFTEST FALLIDO");
        std::process::exit(1);
    }
}

fn exact(args: &[String]) {
    let path = arg(args, "file", "");
    let threads: usize = arg(args, "threads", "12").parse().unwrap();
    let seed: u64 = arg(args, "seed", "0").parse().unwrap();
    let (q, g) = read_matrix(&path);
    let f = Field::new(q);
    let n = g[0].len();
    let k = g.len();
    let rk = rank(&f, &g);
    println!("matriz {}: q={} n={} filas={} rango={}", path, q, n, k, rk);
    assert_eq!(rk, k, "filas dependientes");
    let t0 = std::time::Instant::now();
    let r = min_distance(&f, &g, threads, 0, seed, true);
    for l in &r.log {
        println!("{}", l);
    }
    let w = r.word.unwrap();
    let ww = w.iter().filter(|&&x| x != 0).count();
    println!(
        "RESULTADO: [{},{},{}]_{} exacto={} ({:.1}s); palabra de peso {} en el código: {}",
        n, k, r.d, q, r.exact, t0.elapsed().as_secs_f64(), ww, in_code(&f, &g, &w)
    );
    let ws: Vec<String> = w.iter().map(|x| x.to_string()).collect();
    println!("palabra testigo: {}", ws.join(" "));
}

fn bench(args: &[String]) {
    // velocidad de enumeración en un QT aleatorio
    let q: usize = arg(args, "q", "8").parse().unwrap();
    let l: usize = arg(args, "l", "3").parse().unwrap();
    let m: usize = arg(args, "m", "20").parse().unwrap();
    let t: usize = arg(args, "t", "5").parse().unwrap();
    let threads: usize = arg(args, "threads", "1").parse().unwrap();
    let f = Field::new(q);
    let mut rng = Rng(77);
    let polys: Vec<Vec<u8>> = (1..l).map(|_| (0..m).map(|_| rng.below(q) as u8).collect()).collect();
    let g = qt_code(&f, &polys, 1);
    let order: Vec<usize> = (0..g[0].len()).collect();
    let (rows, piv) = rref(&f, &g, &order);
    let k = rows.len();
    let s = make_infoset(&f, rows, piv, k);
    let best = std::sync::atomic::AtomicU32::new(u32::MAX);
    let wit = Mutex::new(None);
    let t0 = std::time::Instant::now();
    let c = if q == 8 { enum_level::<Ch2>(q, &s, t, threads, 0, &best, &wit) } else { enum_level::<Ch3>(q, &s, t, threads, 0, &best, &wit) };
    let e = t0.elapsed().as_secs_f64();
    println!("{} palabras en {:.2}s = {:.3e}/s ; min {}", c, e, c as f64 / e, best.load(Ordering::Relaxed));
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    match args.get(1).map(|s| s.as_str()) {
        Some("selftest") => selftest(),
        Some("exact") => exact(&args),
        Some("search") => search::search(&args),
        Some("bench") => bench(&args),
        Some("sieve") => {
            // criba intensiva en paralelo sobre varios ficheros: imprime la cota superior encontrada
            let iters: usize = arg(&args, "iters", "300").parse().unwrap();
            let p: usize = arg(&args, "p", "4").parse().unwrap();
            let threads: usize = arg(&args, "threads", "12").parse().unwrap();
            let below: u32 = arg(&args, "below", "0").parse().unwrap();
            let files: Vec<String> = args.iter().skip(2).filter(|a| a.ends_with(".txt")).cloned().collect();
            let next = std::sync::atomic::AtomicUsize::new(0);
            std::thread::scope(|sc| {
                for th in 0..threads {
                    let (files, next) = (&files, &next);
                    sc.spawn(move || loop {
                        let i = next.fetch_add(1, Ordering::Relaxed);
                        if i >= files.len() { break; }
                        let (q, g) = read_matrix(&files[i]);
                        let f = Field::new(q);
                        let mut rng = Rng(1234567 + i as u64 * 7919 + th as u64);
                        let ub = sieve(&f, &g, &mut rng, iters, p, below);
                        println!("{} UB={}", files[i], ub);
                    });
                }
            });
        }
        _ => eprintln!("uso: qtsearch selftest | exact --file M --threads T | search --q 8 --l 3 --m 20 ... | bench"),
    }
}
