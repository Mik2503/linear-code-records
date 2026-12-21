# Genera un script GAP/GUAVA (verifica.g) que construye el código de una matriz de texto plano y:
#  1) comprueba la dimensión, 2) comprueba una palabra testigo de peso d (cota superior),
#  3) comprueba la estructura quasi-twisted si la cabecera la declara,
#  4) llama a MinimumDistance de GUAVA (exacto; para q=8/9 y k grande es fuerza bruta y no termina).
# Uso: python genera_gap.py matriz.txt d_esperada salida.g ["palabra testigo separada por espacios"]
import re
import sys

path, d, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
witness = [int(x) for x in sys.argv[4].split()] if len(sys.argv) > 4 else None
qt = None
q = None
rows = []
for line in open(path, encoding='utf-8'):
    line = line.strip()
    if not line:
        continue
    if line.startswith('#'):
        mm = re.search(r'l=(\d+) m=(\d+) lambda=(\d+)', line)
        if mm and 'punct=0 short=0' in line and 'ext=[]' in line:
            qt = [int(v) for v in mm.groups()]
        body = line[1:].strip()
        if body.startswith('q='):
            q = int(body[2:].split()[0])
        continue
    rows.append([int(x) for x in line.split()])
n, k = len(rows[0]), len(rows)
if q == 8:
    poly = 'x^3+x+1'
    conv = 'function(s) return Sum([0..2], b -> (Int(s / 2^b) mod 2) * a^b); end'
else:
    poly = 'x^2+x+2'
    conv = 'function(s) return (s mod 3) * One(F) + Int(s / 3) * a; end'

NL = '\\n'
g = []
g.append(f'# Verificación con GAP + GUAVA del código [{n},{k},{d}] sobre GF({q})')
g.append(f'# Matriz: {path.replace(chr(92), "/").split("/")[-1]} (elementos como enteros; polinomio {poly}).')
g.append('LoadPackage("guava");')
g.append(f'F := GF({q});')
g.append('x := Indeterminate(F, "x");')
g.append(f'# a = una raíz de {poly} en F. Cualquiera sirve: las raíces son conjugadas por Frobenius,')
g.append('# que conserva los pesos de Hamming, así que la distancia mínima no depende de la elección.')
g.append(f'a := First(Elements(F), e -> Value({poly}, e) = Zero(F));')
g.append(f'conv := {conv};')
g.append(f'M := {rows};')
g.append('G := List(M, row -> List(row, conv));')
g.append('C := GeneratorMatCode(G, F);')
g.append(f'Print("longitud ", WordLength(C), " dimension ", Dimension(C), "{NL}");')
if witness:
    g.append(f'# palabra testigo de peso {d}: da la cota superior d <= {d}')
    g.append(f'w := List({witness}, conv);')
    g.append(f'Print("testigo: peso ", WeightVecFFE(w), " ; pertenece al codigo: ", Codeword(w, F) in C, "{NL}");')
if qt:
    l, m, lam = qt
    g.append(f'# estructura quasi-twisted: índice {l}, bloques de longitud {m}, twist lambda = elemento {lam}')
    g.append(f'l := {l};; m := {m};; lam := conv({lam});;')
    g.append('sh := row -> Concatenation(List([0..l-1], b -> Concatenation([lam*row[b*m+m]], row{[b*m+1..b*m+m-1]})));;')
    g.append(f'Print("invariante por desplazamiento twist: ", ForAll(G, row -> Codeword(sh(row), F) in C), "{NL}");')
g.append('# Distancia mínima exacta. AVISO: GUAVA no tiene Brouwer-Zimmermann para GF(8)/GF(9)')
g.append('# (MinimumWeight solo admite GF(2) y GF(3)); MinimumDistance enumera las q^k palabras y,')
g.append('# para k del orden de 20-25, no termina en un tiempo razonable. Para saltarlo: SOLO_ESTRUCTURA := true;')
g.append('if IsBound(SOLO_ESTRUCTURA) and SOLO_ESTRUCTURA = true then QuitGap(0); fi;')
g.append('t := Runtime();')
g.append('dmin := MinimumDistance(C);')
g.append(f'Print("distancia minima (GUAVA) = ", dmin, " ; esperada {d} ; tiempo ", Runtime() - t, " ms{NL}");')
g.append(f'if dmin = {d} then Print("VERIFICADO{NL}"); else Print("NO COINCIDE{NL}"); fi;')
g.append('QUIT;')
open(out, 'w', encoding='utf-8').write('\n'.join(g) + '\n')
print('escrito', out)
