// Aritmética de GF(8) y GF(9) por tablas, y vectores "bitsliced" para el bucle caliente.
//
// Representación de los elementos como enteros 0..q-1:
//  - GF(8) = GF(2)[a]/(a^3 + a + 1). El entero s = b0 + 2*b1 + 4*b2 representa b0 + b1*a + b2*a^2.
//  - GF(9) = GF(3)[a]/(a^2 + a + 2) (primitivo, comprobado en los tests). El entero s = c0 + 3*c1
//    representa c0 + c1*a, con c0, c1 en {0,1,2}.
// En ambos casos el elemento primitivo a es el entero 2 (GF(8)) o 3 (GF(9)).

#[derive(Clone)]
pub struct Field {
    pub q: usize,
    pub add: Vec<u8>,
    pub mul: Vec<u8>,
    pub inv: Vec<u8>,
    pub neg: Vec<u8>,
    pub prim: u8,
}

impl Field {
    pub fn new(q: usize) -> Field {
        let mut add = vec![0u8; q * q];
        let mut mul = vec![0u8; q * q];
        match q {
            8 => {
                for x in 0..8usize {
                    for y in 0..8usize {
                        add[x * 8 + y] = (x ^ y) as u8;
                        // producto de polinomios sobre GF(2) y reducción módulo a^3+a+1 (0b1011)
                        let mut r: usize = 0;
                        for b in 0..3 {
                            if (y >> b) & 1 == 1 {
                                r ^= x << b;
                            }
                        }
                        for b in (3..5).rev() {
                            if (r >> b) & 1 == 1 {
                                r ^= 0b1011 << (b - 3);
                            }
                        }
                        mul[x * 8 + y] = r as u8;
                    }
                }
            }
            9 => {
                for x in 0..9usize {
                    for y in 0..9usize {
                        let (x0, x1) = (x % 3, x / 3);
                        let (y0, y1) = (y % 3, y / 3);
                        add[x * 9 + y] = (((x0 + y0) % 3) + 3 * ((x1 + y1) % 3)) as u8;
                        // (x0 + x1 a)(y0 + y1 a) = x0y0 + (x0y1+x1y0) a + x1y1 a^2,  a^2 = -a - 2 = 2a + 1
                        let c0 = x0 * y0 + x1 * y1 * 1;
                        let c1 = x0 * y1 + x1 * y0 + x1 * y1 * 2;
                        mul[x * 9 + y] = ((c0 % 3) + 3 * (c1 % 3)) as u8;
                    }
                }
            }
            _ => panic!("solo q=8 o q=9"),
        }
        let mut inv = vec![0u8; q];
        let mut neg = vec![0u8; q];
        for x in 0..q {
            for y in 0..q {
                if mul[x * q + y] == 1 {
                    inv[x] = y as u8;
                }
                if add[x * q + y] == 0 {
                    neg[x] = y as u8;
                }
            }
        }
        let prim = if q == 8 { 2 } else { 3 };
        Field { q, add, mul, inv, neg, prim }
    }
    #[inline]
    pub fn a(&self, x: u8, y: u8) -> u8 {
        self.add[x as usize * self.q + y as usize]
    }
    #[inline]
    pub fn m(&self, x: u8, y: u8) -> u8 {
        self.mul[x as usize * self.q + y as usize]
    }
    #[inline]
    pub fn s(&self, x: u8, y: u8) -> u8 {
        self.a(x, self.neg[y as usize])
    }
}

pub type BV = [u128; 4];

pub trait Arith: Send + Sync + 'static {
    fn addv(a: &BV, b: &BV) -> BV;
}

/// característica 2: suma = XOR en cada plano
pub struct Ch2;
impl Arith for Ch2 {
    #[inline(always)]
    fn addv(a: &BV, b: &BV) -> BV {
        [a[0] ^ b[0], a[1] ^ b[1], a[2] ^ b[2], 0]
    }
}

/// característica 3: dos componentes GF(3), cada una en dos planos (p = [v==1], m = [v==2])
pub struct Ch3;
#[inline(always)]
fn gf3add(xp: u128, xm: u128, yp: u128, ym: u128) -> (u128, u128) {
    let xz = !(xp | xm);
    let yz = !(yp | ym);
    let sp = (xp & yz) | (yp & xz) | (xm & ym);
    let sm = (xm & yz) | (ym & xz) | (xp & yp);
    (sp, sm)
}
impl Arith for Ch3 {
    #[inline(always)]
    fn addv(a: &BV, b: &BV) -> BV {
        let (p0, m0) = gf3add(a[0], a[1], b[0], b[1]);
        let (p1, m1) = gf3add(a[2], a[3], b[2], b[3]);
        [p0, m0, p1, m1]
    }
}

#[inline(always)]
pub fn wt(v: &BV) -> u32 {
    (v[0] | v[1] | v[2] | v[3]).count_ones()
}

pub fn to_bv(q: usize, v: &[u8]) -> BV {
    assert!(v.len() <= 128);
    let mut r = [0u128; 4];
    for (i, &s) in v.iter().enumerate() {
        let s = s as usize;
        if q == 8 {
            for b in 0..3 {
                if (s >> b) & 1 == 1 {
                    r[b] |= 1u128 << i;
                }
            }
        } else {
            let (c0, c1) = (s % 3, s / 3);
            if c0 == 1 { r[0] |= 1u128 << i; }
            if c0 == 2 { r[1] |= 1u128 << i; }
            if c1 == 1 { r[2] |= 1u128 << i; }
            if c1 == 2 { r[3] |= 1u128 << i; }
        }
    }
    r
}

pub fn from_bv(q: usize, v: &BV, len: usize) -> Vec<u8> {
    (0..len)
        .map(|i| {
            let bit = |p: usize| ((v[p] >> i) & 1) as usize;
            if q == 8 {
                (bit(0) + 2 * bit(1) + 4 * bit(2)) as u8
            } else {
                ((bit(0) + 2 * bit(1)) + 3 * (bit(2) + 2 * bit(3))) as u8
            }
        })
        .collect()
}
