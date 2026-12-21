// Búsqueda de códigos QT de un generador y modificaciones (extensión, punzado, acortado).
use crate::code::*;
use crate::gf::*;
use crate::{arg, load_table, write_matrix};
use std::collections::HashMap;
use std::io::Write;
use std::sync::atomic::{AtomicBool, AtomicU32, AtomicU64, Ordering};
use std::sync::{Arc, Mutex};

// ---------- polinomios sobre GF(q) (coeficientes de grado creciente) ----------
fn pdiv_exact(f: &Field, num: &[u8], den: &[u8]) -> Option<Vec<u8>> {
    // división exacta num / den (den mónico); None si no divide
    let mut r = num.to_vec();
    let dd = den.len() - 1;
    if r.len() < den.len() {
        return None;
    }
    let mut quo = vec![0u8; r.len() - dd];
    for i in (0..quo.len()).rev() {
        let c = r[i + dd];
        if c != 0 {
            quo[i] = c;
            for j in 0..=dd {
                let v = f.m(c, den[j]);
                r[i + j] = f.s(r[i + j], v);
            }
        }
    }
    if r.iter().all(|&x| x == 0) {
        Some(quo)
    } else {
        None
    }
}

pub fn pmul(f: &Field, a: &[u8], b: &[u8]) -> Vec<u8> {
    let mut r = vec![0u8; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            r[i + j] = f.a(r[i + j], f.m(x, y));
        }
    }
    r
}

/// Factores de x^m - lambda: irreducibles de grado <= 4 por división de prueba, y el resto como un bloque.
pub fn factor_xm(f: &Field, m: usize, lambda: u8) -> Vec<Vec<u8>> {
    let q = f.q;
    let mut p = vec![0u8; m + 1];
    p[0] = f.neg[lambda as usize];
    p[m] = 1;
    let mut facs = Vec::new();
    for d in 1..=4usize {
        let total = q.pow(d as u32);
        for idx in 0..total {
            let mut cand = vec![0u8; d + 1];
            let mut x = idx;
            for c in cand.iter_mut().take(d) {
                *c = (x % q) as u8;
                x /= q;
            }
            cand[d] = 1;
            while p.len() > d {
                match pdiv_exact(f, &p, &cand) {
                    Some(qq) => {
                        facs.push(cand.clone());
                        p = qq;
                    }
                    None => break,
                }
            }
        }
    }
    if p.len() > 1 {
        facs.push(p);
    }
    facs
}

/// Filas x^i * h(x) mod (x^m - lambda), i = 0..k-1.
fn twist_rows(f: &Field, h: &[u8], lambda: u8, k: usize) -> Mat {
    let m = h.len();
    let mut rows = vec![h.to_vec()];
    for i in 1..k {
        let prev = &rows[i - 1];
        let mut r = vec![0u8; m];
        r[0] = f.m(lambda, prev[m - 1]);
        r[1..m].copy_from_slice(&prev[0..m - 1]);
        rows.push(r);
    }
    rows
}

fn reduce_mod(f: &Field, a: &[u8], m: usize, lambda: u8) -> Vec<u8> {
    let mut r = vec![0u8; m];
    for (i, &c) in a.iter().enumerate() {
        let mut v = c;
        for _ in 0..(i / m) {
            v = f.m(v, lambda);
        }
        r[i % m] = f.a(r[i % m], v);
    }
    r
}

/// Subcódigo con ceros en las s primeras coordenadas, que luego se eliminan.
pub fn shorten(f: &Field, g: &Mat, s: usize) -> Mat {
    let n = g[0].len();
    let order: Vec<usize> = (0..n).collect();
    let (rows, piv) = rref(f, g, &order);
    rows.iter()
        .zip(piv.iter())
        .filter(|(_, p)| **p >= s)
        .map(|(r, _)| r[s..].to_vec())
        .collect()
}

pub struct Spec {
    pub q: usize,
    pub l: usize,
    pub m: usize,
    pub gdeg: usize,
    pub ext: usize,
    pub punct: usize,
    pub short: usize,
}
impl Spec {
    pub fn nk(&self) -> (usize, usize) {
        (
            self.l * self.m + self.ext - self.punct - self.short,
            self.m - self.gdeg - self.short,
        )
    }
}

/// QT de un generador (g, f_1..f_l): [l*m, m-deg g]; + ext columnas aleatorias; - punct últimas columnas;
/// acortado en las `short` primeras coordenadas.
pub fn build(f: &Field, sp: &Spec, rng: &mut Rng, lam_arg: &str, facs: &HashMap<u8, Vec<Vec<u8>>>) -> Option<(Mat, String)> {
    let q = sp.q;
    let m = sp.m;
    let lambda: u8 = if lam_arg == "all" { 1 + rng.below(q - 1) as u8 } else { lam_arg.parse().unwrap() };
    let k0 = m - sp.gdeg;
    let mut gpoly = vec![1u8];
    if sp.gdeg > 0 {
        let fl = &facs[&lambda];
        let mut idx: Vec<usize> = (0..fl.len()).collect();
        rng.shuffle(&mut idx);
        let mut deg = 0;
        for i in idx {
            let d = fl[i].len() - 1;
            if deg + d <= sp.gdeg {
                gpoly = pmul(f, &gpoly, &fl[i]);
                deg += d;
            }
        }
        if deg != sp.gdeg {
            return None;
        }
    }
    let mut polys: Vec<Vec<u8>> = Vec::new();
    let mut g: Mat = vec![Vec::new(); k0];
    for j in 0..sp.l {
        let fj: Vec<u8> = if j == 0 && sp.gdeg == 0 {
            let mut v = vec![0u8; m];
            v[0] = 1;
            v
        } else {
            (0..m).map(|_| rng.below(q) as u8).collect()
        };
        let h = reduce_mod(f, &pmul(f, &gpoly, &fj), m, lambda);
        let rows = twist_rows(f, &h, lambda, k0);
        for i in 0..k0 {
            g[i].extend_from_slice(&rows[i]);
        }
        polys.push(fj);
    }
    let mut extcols: Vec<Vec<u8>> = Vec::new();
    for _ in 0..sp.ext {
        let col: Vec<u8> = (0..k0).map(|_| rng.below(q) as u8).collect();
        for i in 0..k0 {
            g[i].push(col[i]);
        }
        extcols.push(col);
    }
    for row in g.iter_mut() {
        let len = row.len();
        row.truncate(len - sp.punct);
    }
    if rank(f, &g) < k0 {
        return None;
    }
    let g = if sp.short > 0 { shorten(f, &g, sp.short) } else { g };
    let s = |v: &Vec<u8>| v.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(",");
    let desc = format!(
        "QT un generador: l={} m={} lambda={} g=[{}] f=[{}] ext=[{}] punct={} short={}\n(polinomios en grado creciente; filas x^i g f_j mod x^m-lambda, i<{}; columnas extra tras los bloques; luego se quitan las {} últimas columnas y se acorta en las {} primeras)",
        sp.l,
        m,
        lambda,
        s(&gpoly),
        polys.iter().map(s).collect::<Vec<_>>().join("] ["),
        extcols.iter().map(s).collect::<Vec<_>>().join("] ["),
        sp.punct,
        sp.short,
        k0,
        sp.punct,
        sp.short
    );
    Some((g, desc))
}

pub fn search(args: &[String]) {
    let q: usize = arg(args, "q", "8").parse().unwrap();
    let sp = Spec {
        q,
        l: arg(args, "l", "2").parse().unwrap(),
        m: arg(args, "m", "20").parse().unwrap(),
        gdeg: arg(args, "gdeg", "0").parse().unwrap(),
        ext: arg(args, "ext", "0").parse().unwrap(),
        punct: arg(args, "punct", "0").parse().unwrap(),
        short: arg(args, "short", "0").parse().unwrap(),
    };
    let threads: usize = arg(args, "threads", "12").parse().unwrap();
    let minutes: f64 = arg(args, "minutes", "10").parse().unwrap();
    let iters: usize = arg(args, "iters", "30").parse().unwrap();
    let p: usize = arg(args, "p", "3").parse().unwrap();
    let seed: u64 = arg(args, "seed", "1").parse().unwrap();
    let lam_arg = arg(args, "lambda", "all");
    let table = load_table(&arg(args, "table", "../investigacion/datos/tablas_parseadas.csv"));
    let out = arg(args, "out", ".");
    std::fs::create_dir_all(&out).unwrap();
    let (n, k) = sp.nk();
    let (lo, up) = table[&(q, n, k)];
    let target = lo + 1;
    let save: u32 = arg(args, "save", &lo.to_string()).parse().unwrap();
    let f = Field::new(q);
    let mut facs = HashMap::new();
    for lam in 1..q as u8 {
        facs.insert(lam, factor_xm(&f, sp.m, lam));
    }
    let mut logf = std::fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(format!("{}/log.txt", out))
        .unwrap();
    let msg = format!(
        "== búsqueda q={} celda [{},{}] (QT l={} m={} gdeg={} ext={} punct={} short={}) lambda={} tabla {}-{} objetivo d>={} guardar d>={} hilos={} criba iters={} p={} minutos={} semilla={}",
        q, n, k, sp.l, sp.m, sp.gdeg, sp.ext, sp.punct, sp.short, lam_arg, lo, up, target, save, threads, iters, p, minutes, seed
    );
    println!("{}", msg);
    writeln!(logf, "{}", msg).unwrap();
    if sp.gdeg > 0 {
        for lam in 1..q as u8 {
            let degs: Vec<usize> = facs[&lam].iter().map(|v| v.len() - 1).collect();
            writeln!(logf, "grados de los factores de x^{}-{}: {:?}", sp.m, lam, degs).unwrap();
        }
    }
    let logf = Arc::new(Mutex::new(logf));
    let tried = AtomicU64::new(0);
    let hist = Mutex::new(vec![0u64; n + 2]);
    let stop = AtomicBool::new(false);
    let t0 = std::time::Instant::now();
    let ncand = AtomicU64::new(0);
    let best_seen = AtomicU32::new(0);
    std::thread::scope(|sc| {
        for th in 0..threads {
            let (f, tried, hist, stop, ncand, sp, facs, best_seen) =
                (&f, &tried, &hist, &stop, &ncand, &sp, &facs, &best_seen);
            let logf = logf.clone();
            let out = out.clone();
            let lam_arg = lam_arg.clone();
            sc.spawn(move || {
                let mut rng = Rng(seed.wrapping_mul(0x9E3779B97F4A7C15) ^ (th as u64 + 1).wrapping_mul(0x2545F4914F6CDD1D));
                for _ in 0..5 {
                    rng.next();
                }
                while !stop.load(Ordering::Relaxed) {
                    if t0.elapsed().as_secs_f64() > minutes * 60.0 {
                        stop.store(true, Ordering::Relaxed);
                        break;
                    }
                    let Some((g, desc)) = build(f, sp, &mut rng, &lam_arg, facs) else { continue };
                    if g.len() != k {
                        continue;
                    }
                    let mut ub = sieve(f, &g, &mut rng, 3, 2, save);
                    if ub >= save {
                        ub = sieve(f, &g, &mut rng, iters, p, save).min(ub);
                    }
                    tried.fetch_add(1, Ordering::Relaxed);
                    hist.lock().unwrap()[(ub as usize).min(n + 1)] += 1;
                    best_seen.fetch_max(ub.min(n as u32), Ordering::Relaxed);
                    if ub >= save {
                        let c = ncand.fetch_add(1, Ordering::Relaxed);
                        let tag = if ub >= target { "CANDIDATO" } else if ub >= lo { "iguala" } else { "cerca" };
                        let fname = format!("{}/{}_{}_{}_s{}_{}.txt", out, tag, n, k, seed, c);
                        write_matrix(std::path::Path::new(&fname), q, &g, &format!("{}\ncriba UB={}", desc, ub));
                        let msg = format!("[{:.0}s] {} UB(criba)={} -> {}", t0.elapsed().as_secs_f64(), tag, ub, fname);
                        println!("{}", msg);
                        writeln!(logf.lock().unwrap(), "{}", msg).unwrap();
                    }
                }
            });
        }
        let logf2 = logf.clone();
        let (tried, stop) = (&tried, &stop);
        sc.spawn(move || {
            let mut last = 0.0;
            while !stop.load(Ordering::Relaxed) {
                std::thread::sleep(std::time::Duration::from_millis(500));
                let e = t0.elapsed().as_secs_f64();
                if e - last >= 300.0 {
                    last = e;
                    let msg = format!("[{:.0}s] probados {}", e, tried.load(Ordering::Relaxed));
                    writeln!(logf2.lock().unwrap(), "{}", msg).unwrap();
                }
            }
        });
    });
    let h = hist.lock().unwrap().clone();
    let hs: Vec<String> = h
        .iter()
        .enumerate()
        .filter(|(_, c)| **c > 0)
        .map(|(d, c)| format!("{}:{}", d, c))
        .collect();
    let msg = format!(
        "FIN [{:.0}s] probados {} ; guardados (UB>={}) {} ; mejor UB(criba) visto {} (cota tabla {}) ; histograma (la criba se corta al bajar de {}) {}",
        t0.elapsed().as_secs_f64(),
        tried.load(Ordering::Relaxed),
        save,
        ncand.load(Ordering::Relaxed),
        best_seen.load(Ordering::Relaxed),
        lo,
        save,
        hs.join(" ")
    );
    println!("{}", msg);
    writeln!(logf.lock().unwrap(), "{}", msg).unwrap();
}
