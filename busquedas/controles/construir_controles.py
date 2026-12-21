# Construye matrices de control a partir de páginas de codetables.de (Magma).
import re, sys
D = '../../investigacion/datos/muestras/'
def gf8():
    # a^3=a+1 ; enteros b0+2b1+4b2 ; w = a = 2
    def mul(x, y):
        r = 0
        for b in range(3):
            if (y >> b) & 1: r ^= x << b
        for b in (4, 3):
            if (r >> b) & 1: r ^= 0b1011 << (b - 3)
        return r
    return mul, (lambda x, y: x ^ y), 2
def gf9():
    def mul(x, y):
        x0, x1, y0, y1 = x % 3, x // 3, y % 3, y // 3
        return (x0*y0 + x1*y1) % 3 + 3*((x0*y1 + x1*y0 + 2*x1*y1) % 3)
    def add(x, y): return (x % 3 + y % 3) % 3 + 3*((x//3 + y//3) % 3)
    # w de Magma: raíz de x^2+2x+2 (Conway). Buscarla en nuestra representación.
    w = [b for b in range(9) if add(add(mul(b, b), mul(2, b)), 2) == 0][0]
    return mul, add, w
def power(mul, w, e):
    r = 1
    for _ in range(e): r = mul(r, w)
    return r
def elem(tok, mul, w):
    tok = tok.strip()
    if tok == '0': return 0
    if tok == '1': return 1
    if tok == '2': return 2 if True else None
    if tok == 'w': return w
    m = re.fullmatch(r'(\d)?\*?w\^(\d+)', tok)
    if m:
        c = int(m.group(1) or 1); return mul(c, power(mul, w, int(m.group(2)))) if c != 1 else power(mul, w, int(m.group(2)))
    m = re.fullmatch(r'(\d)\*w', tok)
    if m: return mul(int(m.group(1)), w)
    raise ValueError(tok)
def write(name, q, rows, hdr):
    with open(name, 'w', encoding='utf-8') as f:
        f.write(f'# q={q}\n')
        f.write('# GF(8)=GF(2)[a]/(a^3+a+1); entero b0+2b1+4b2\n' if q == 8 else '# GF(9)=GF(3)[a]/(a^2+a+2); entero c0+3c1\n')
        f.write(f'# {hdr}\n')
        for r in rows: f.write(' '.join(map(str, r)) + '\n')
# 1) [39,13,20]_8 matriz almacenada (Grassl-Han)
mul, add, w = gf8()
txt = re.sub('<[^>]*>', ' ', open(D + 'lineal_q8_n39_k13.html', encoding='utf-8', errors='ignore').read())
rows = [[elem(t, mul, w) for t in r.split(',')] for r in re.findall(r'\[ (1, 0, 0[^\]]*|0, [^\]]*) \]', txt)]
rows = [r for r in rows if len(r) == 39]
assert len(rows) == 13, len(rows)
write('ctrl_39_13_8.txt', 8, rows, 'codetables [39,13,20]_8 GraHan, matriz almacenada (control positivo, d=20)')
# 2) [43,21,16]_9 cíclico con polinomio generador
mul, add, w = gf9()
txt = re.sub('<[^>]*>', ' ', open(D + 'lineal_q9_n38_k18.html', encoding='utf-8', errors='ignore').read())
poly = re.search(r'generating polynomial (.*?)\s*\[2\]', txt, re.S).group(1)
coef = [0]*23
for term in poly.replace(' ', '').split('+'):
    m = re.fullmatch(r'(?:(.+?)\*)?x(?:\^(\d+))?', term)
    if m:
        deg = int(m.group(2) or 1); c = elem(m.group(1), mul, w) if m.group(1) else 1
    else:
        deg = 0; c = elem(term, mul, w)
    coef[deg] = c
assert coef[22] == 1
n, k = 43, 21
rows = [[0]*i + coef + [0]*(n - 23 - i) for i in range(k)]
write('ctrl_43_21_9.txt', 9, rows, 'codetables: cíclico [43,21,16]_9 (página [38,18]_9), w=raíz de x^2+2x+2 (control positivo, d=16)')
print('ok')
