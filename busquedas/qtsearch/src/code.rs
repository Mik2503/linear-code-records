// Álgebra lineal, conjuntos de información y distancia mínima (Brouwer–Zimmermann) sobre GF(q).
use crate::gf::*;
use std::sync::atomic::{AtomicBool, AtomicU32, AtomicUsize, Ordering};
use std::sync::Mutex;

pub type Mat = Vec<Vec<u8>>;

pub struct Rng(pub u64);
impl Rng {
    pub fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    pub fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
    pub fn shuffle<T>(&mut self, v: &mut [T]) {
        for i in (1..v.len()).rev() {
            let j = self.below(i + 1);
            v.swap(i, j);
        }
    }
}

/// Reducción por filas siguiendo las columnas en el orden `order`. Devuelve (filas reducidas, pivotes).
/// Las filas nulas se eliminan; la fila i tiene un 1 en la columna pivots[i] y 0 en los demás pivotes.
pub fn rref(f: &Field, g: &Mat, order: &[usize]) -> (Mat, Vec<usize>) {
    let mut m: Mat = g.clone();
    let rows = m.len();
    let mut piv = Vec::new();
    let mut r = 0;
    for &c in order {
        if r == rows {
            break;
        }
        let Some(p) = (r..rows).find(|&i| m[i][c] != 0) else { continue };
        m.swap(r, p);
        let iv = f.inv[m[r][c] as usize];
        for x in m[r].iter_mut() {
            *x = f.m(*x, iv);
        }
        for i in 0..rows {
            if i != r && m[i][c] != 0 {
                let t = m[i][c];
                for j in 0..m[i].len() {
                    let v = f.m(t, m[r][j]);
                    m[i][j] = f.s(m[i][j], v);
                }
            }
        }
        piv.push(c);
        r += 1;
    }
    m.truncate(r);
    (m, piv)
}

pub fn rank(f: &Field, g: &Mat) -> usize {
    let n = g[0].len();
    let order: Vec<usize> = (0..n).collect();
    rref(f, g, &order).1.len()
}

/// Un conjunto de información preparado para enumerar.
pub struct InfoSet {
    pub rows: Mat,          // filas reducidas (k x n)
    pub pivots: Vec<usize>, // k pivotes
    pub nonpiv: Vec<usize>, // n-k columnas restantes
    pub mults: Vec<Vec<BV>>, // mults[i][c] = c * (fila i restringida a nonpiv), c = 0..q-1
    pub r: usize,           // rango "propio" (pivotes dentro de su bloque disjunto)
}

pub fn make_infoset(f: &Field, rows: Mat, pivots: Vec<usize>, r: usize) -> InfoSet {
    let n = rows[0].len();
    let pset: std::collections::HashSet<usize> = pivots.iter().cloned().collect();
    let nonpiv: Vec<usize> = (0..n).filter(|c| !pset.contains(c)).collect();
    let mults = rows
        .iter()
        .map(|row| {
            (0..f.q)
                .map(|c| {
                    let v: Vec<u8> = nonpiv.iter().map(|&j| f.m(c as u8, row[j])).collect();
                    to_bv(f.q, &v)
                })
                .collect()
        })
        .collect();
    InfoSet { rows, pivots, nonpiv, mults, r }
}

/// Conjuntos de información disjuntos (Zimmermann). El orden inicial de columnas es `perm`.
pub fn disjoint_infosets(f: &Field, g: &Mat, perm: &[usize]) -> Vec<InfoSet> {
    let k = g.len();
    let mut used = vec![false; g[0].len()];
    let mut sets = Vec::new();
    loop {
        let rem: Vec<usize> = perm.iter().cloned().filter(|&c| !used[c]).collect();
        if rem.is_empty() {
            break;
        }
        let mut order = rem.clone();
        order.extend(perm.iter().cloned().filter(|&c| used[c]));
        let (rows, piv) = rref(f, g, &order);
        assert_eq!(piv.len(), k, "la matriz no tiene rango completo");
        let own: Vec<usize> = piv.iter().cloned().filter(|&c| !used[c]).collect();
        let r = own.len();
        if r == 0 {
            break;
        }
        for &c in &own {
            used[c] = true;
        }
        sets.push(make_infoset(f, rows, piv, r));
    }
    sets
}

/// Resultado de enumerar un nivel.
pub struct Witness {
    pub weight: u32,
    pub coeffs: Vec<(usize, u8)>, // (fila, coeficiente)
}

/// Enumera todos los mensajes de peso exactamente t (proyectivamente: primer coeficiente = 1)
/// sobre el conjunto `s` y devuelve el mínimo peso de palabra encontrado.
/// `abort_below`: si se encuentra un peso < abort_below, se para (modo criba). 0 = no parar.
pub fn enum_level<A: Arith>(
    q: usize,
    s: &InfoSet,
    t: usize,
    threads: usize,
    abort_below: u32,
    best: &AtomicU32,
    witness: &Mutex<Option<Witness>>,
) -> u64 {
    let k = s.mults.len();
    if t == 0 || t > k {
        return 0;
    }
    let stop = AtomicBool::new(false);
    // unidades de trabajo: (i1, i2, c2) o (i1) si t == 1
    let mut units: Vec<(usize, usize, u8)> = Vec::new();
    if t == 1 {
        for i in 0..k {
            units.push((i, usize::MAX, 0));
        }
    } else {
        for i1 in 0..k {
            for i2 in i1 + 1..k {
                if k - i2 - 1 < t - 2 {
                    continue;
                }
                for c2 in 1..q as u8 {
                    units.push((i1, i2, c2));
                }
            }
        }
        // primero las más pesadas
        units.sort_by_key(|&(_, i2, _)| i2);
    }
    let next = AtomicUsize::new(0);
    let count = AtomicUsize::new(0);
    let work = || {
        let mut path: Vec<(usize, u8)> = Vec::with_capacity(t);
        let mut cnt: u64 = 0;
        loop {
            if stop.load(Ordering::Relaxed) {
                break;
            }
            let u = next.fetch_add(1, Ordering::Relaxed);
            if u >= units.len() {
                break;
            }
            let (i1, i2, c2) = units[u];
            path.clear();
            path.push((i1, 1));
            if t == 1 {
                let acc = s.mults[i1][1];
                let w = 1 + wt(&acc);
                cnt += 1;
                report(w, &path, best, witness, abort_below, &stop);
                continue;
            }
            path.push((i2, c2));
            let acc = A::addv(&s.mults[i1][1], &s.mults[i2][c2 as usize]);
            rec::<A>(q, s, i2 + 1, t - 2, t as u32, acc, &mut path, best, witness, abort_below, &stop, &mut cnt);
        }
        count.fetch_add(cnt as usize, Ordering::Relaxed);
    };
    if threads <= 1 {
        work();
    } else {
        std::thread::scope(|sc| {
            for _ in 0..threads {
                sc.spawn(&work);
            }
        });
    }
    count.load(Ordering::Relaxed) as u64
}

#[inline(always)]
fn report(
    w: u32,
    path: &[(usize, u8)],
    best: &AtomicU32,
    witness: &Mutex<Option<Witness>>,
    abort_below: u32,
    stop: &AtomicBool,
) {
    if w < best.load(Ordering::Relaxed) {
        let prev = best.fetch_min(w, Ordering::Relaxed);
        if w < prev {
            let mut wl = witness.lock().unwrap();
            if wl.as_ref().map_or(true, |x| w < x.weight) {
                *wl = Some(Witness { weight: w, coeffs: path.to_vec() });
            }
        }
        if w < abort_below {
            stop.store(true, Ordering::Relaxed);
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn rec<A: Arith>(
    q: usize,
    s: &InfoSet,
    start: usize,
    left: usize,
    t: u32,
    acc: BV,
    path: &mut Vec<(usize, u8)>,
    best: &AtomicU32,
    witness: &Mutex<Option<Witness>>,
    abort_below: u32,
    stop: &AtomicBool,
    cnt: &mut u64,
) {
    let k = s.mults.len();
    if left == 0 {
        let w = t + wt(&acc);
        *cnt += 1;
        if w < best.load(Ordering::Relaxed) {
            report(w, path, best, witness, abort_below, stop);
        }
        return;
    }
    if left == 1 {
        let mut localmin = u32::MAX;
        let mut arg = (0usize, 0u8);
        for j in start..k {
            let row = &s.mults[j];
            for c in 1..q {
                let w = wt(&A::addv(&acc, &row[c]));
                if w < localmin {
                    localmin = w;
                    arg = (j, c as u8);
                }
            }
        }
        *cnt += ((k - start) * (q - 1)) as u64;
        let w = t + localmin;
        if w < best.load(Ordering::Relaxed) {
            path.push(arg);
            report(w, path, best, witness, abort_below, stop);
            path.pop();
        }
        return;
    }
    if stop.load(Ordering::Relaxed) {
        return;
    }
    for j in start..=(k - left) {
        for c in 1..q {
            path.push((j, c as u8));
            let a2 = A::addv(&acc, &s.mults[j][c]);
            rec::<A>(q, s, j + 1, left - 1, t, a2, path, best, witness, abort_below, stop, cnt);
            path.pop();
        }
    }
}

/// Palabra completa a partir de un testigo sobre un conjunto de información.
pub fn witness_word(f: &Field, s: &InfoSet, w: &Witness) -> Vec<u8> {
    let n = s.rows[0].len();
    let mut v = vec![0u8; n];
    for &(i, c) in &w.coeffs {
        for j in 0..n {
            v[j] = f.a(v[j], f.m(c, s.rows[i][j]));
        }
    }
    v
}

pub struct MDResult {
    pub d: u32,
    pub exact: bool,
    pub word: Option<Vec<u8>>,
    pub log: Vec<String>,
}

/// Distancia mínima exacta por Brouwer–Zimmermann con conjuntos disjuntos.
/// Si `abort_below` > 0 y se encuentra una palabra de peso < abort_below, se devuelve en seguida (exact=false).
/// Si `prove_at_least` > 0, para en cuanto la cota inferior alcanza ese valor (exact solo si LB >= UB).
pub fn min_distance(f: &Field, g: &Mat, threads: usize, abort_below: u32, perm_seed: u64, verbose: bool) -> MDResult {
    let n = g[0].len();
    let k = g.len();
    let mut perm: Vec<usize> = (0..n).collect();
    if perm_seed != 0 {
        Rng(perm_seed).shuffle(&mut perm);
    }
    let sets = disjoint_infosets(f, g, &perm);
    let best = AtomicU32::new(u32::MAX);
    let wit = Mutex::new(None);
    let mut log = Vec::new();
    let ranks: Vec<usize> = sets.iter().map(|s| s.r).collect();
    log.push(format!("conjuntos de información disjuntos: {} con rangos {:?}", sets.len(), ranks));
    let mut done = vec![0usize; sets.len()];
    let mut best_set = 0usize;
    // la cota superior inicial: peso mínimo de las filas reducidas
    for (si, s) in sets.iter().enumerate() {
        for row in &s.rows {
            let w = row.iter().filter(|&&x| x != 0).count() as u32;
            if w < best.load(Ordering::Relaxed) {
                best.store(w, Ordering::Relaxed);
                *wit.lock().unwrap() = None;
                best_set = si;
                let _ = best_set;
            }
        }
    }
    let mut wit_set: Option<usize> = None;
    let t0 = std::time::Instant::now();
    for t in 1..=k {
        for (si, s) in sets.iter().enumerate() {
            // un conjunto que todavía no aporta a la cota inferior no se enumera (no hace falta para la exactitud)
            if (t as i64 + 1 - (k as i64 - s.r as i64)) <= 0 {
                continue;
            }
            let before = best.load(Ordering::Relaxed);
            let cnt = if f.q == 8 {
                enum_level::<Ch2>(f.q, s, t, threads, abort_below, &best, &wit)
            } else {
                enum_level::<Ch3>(f.q, s, t, threads, abort_below, &best, &wit)
            };
            let after = best.load(Ordering::Relaxed);
            if after < before {
                wit_set = Some(si);
            }
            done[si] = t;
            let lb: i64 = sets
                .iter()
                .enumerate()
                .map(|(i, s)| (done[i] as i64 + 1 - (k as i64 - s.r as i64)).max(0))
                .sum();
            let ub = after;
            let msg = format!(
                "nivel w={} conjunto {} (rango {}): {} palabras, UB={} LB={} ({:.1}s)",
                t, si, s.r, cnt, ub, lb, t0.elapsed().as_secs_f64()
            );
            if verbose {
                eprintln!("{}", msg);
            }
            log.push(msg);
            if abort_below > 0 && ub < abort_below {
                return MDResult { d: ub, exact: false, word: None, log };
            }
            if lb >= ub as i64 {
                let word = wit_set.and_then(|si| wit.lock().unwrap().as_ref().map(|w| witness_word(f, &sets[si], w)));
                let word = word.or_else(|| {
                    // el mínimo vino de una fila reducida
                    sets.iter().flat_map(|s| s.rows.iter()).find(|r| r.iter().filter(|&&x| x != 0).count() as u32 == ub).cloned()
                });
                return MDResult { d: ub, exact: true, word, log };
            }
        }
    }
    unreachable!()
}

/// Cota superior rápida (criba): conjuntos de información aleatorios, mensajes de peso <= p.
/// Devuelve el menor peso visto; para en cuanto encuentra uno < abort_below.
pub fn sieve(f: &Field, g: &Mat, rng: &mut Rng, iters: usize, p: usize, abort_below: u32) -> u32 {
    let n = g[0].len();
    let best = AtomicU32::new(u32::MAX);
    let wit = Mutex::new(None);
    let mut perm: Vec<usize> = (0..n).collect();
    for _ in 0..iters {
        rng.shuffle(&mut perm);
        let (rows, piv) = rref(f, g, &perm);
        for row in &rows {
            let w = row.iter().filter(|&&x| x != 0).count() as u32;
            best.fetch_min(w, Ordering::Relaxed);
        }
        let k = rows.len();
        let s = make_infoset(f, rows, piv, k);
        for t in 1..=p {
            if f.q == 8 {
                enum_level::<Ch2>(f.q, &s, t, 1, abort_below, &best, &wit);
            } else {
                enum_level::<Ch3>(f.q, &s, t, 1, abort_below, &best, &wit);
            }
            if best.load(Ordering::Relaxed) < abort_below {
                return best.load(Ordering::Relaxed);
            }
        }
    }
    best.load(Ordering::Relaxed)
}

/// Fuerza bruta (solo para controles): todas las q^k palabras.
pub fn brute_distance(f: &Field, g: &Mat) -> u32 {
    let k = g.len();
    let n = g[0].len();
    let total = f.q.pow(k as u32);
    let mut best = u32::MAX;
    for idx in 1..total {
        let mut x = idx;
        let mut v = vec![0u8; n];
        for i in 0..k {
            let c = (x % f.q) as u8;
            x /= f.q;
            if c != 0 {
                for j in 0..n {
                    v[j] = f.a(v[j], f.m(c, g[i][j]));
                }
            }
        }
        let w = v.iter().filter(|&&x| x != 0).count() as u32;
        if w > 0 && w < best {
            best = w;
        }
    }
    best
}

/// Comprueba que una palabra está en el código: rango de G no aumenta al añadirla.
pub fn in_code(f: &Field, g: &Mat, v: &[u8]) -> bool {
    let mut g2 = g.clone();
    g2.push(v.to_vec());
    rank(f, &g2) == rank(f, g)
}
