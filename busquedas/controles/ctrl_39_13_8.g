# Verificación independiente con GAP + GUAVA del código [39,13,20] sobre GF(8)
# Representación de la matriz: ver cabecera de ctrl_39_13_8.txt (polinomio x^3+x+1).
LoadPackage("guava");
F := GF(8);
x := Indeterminate(F, "x");
# a = una raíz de x^3+x+1 en F (cualquiera de ellas: las raíces son conjugadas por Frobenius,
# que conserva los pesos, así que la distancia mínima no depende de cuál se elija)
a := First(Elements(F), e -> Value(x^3+x+1, e) = Zero(F));
conv := function(s) return Sum([0..2], b -> ((Int(s / 2^b)) mod 2) * a^b); end;
M := [[1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 4, 6, 2, 3, 6, 3, 4, 0, 6, 5, 5, 6, 5, 5, 6, 0, 4, 3, 6, 3, 2, 6, 4, 3, 1], [0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 4, 7, 1, 5, 5, 6, 1, 5, 4, 5, 4, 7, 0, 4, 7, 0, 6, 6, 3, 6, 1, 0, 7, 0, 1, 2], [0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 4, 7, 1, 5, 5, 6, 1, 5, 4, 5, 4, 7, 0, 4, 7, 0, 6, 6, 3, 6, 1, 0, 7, 5, 0], [0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 7, 1, 0, 2, 3, 1, 7, 7, 1, 1, 2, 3, 0, 1, 6, 0, 7, 1, 4, 2, 1, 3, 5, 1, 4, 3], [0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 3, 7, 2, 1, 5, 2, 3, 7, 7, 4, 7, 5, 5, 4, 0, 0, 3, 2, 2, 1, 3, 5, 1, 1, 1], [0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 5, 5, 5, 1, 7, 6, 6, 3, 1, 2, 1, 1, 0, 0, 2, 0, 4, 0, 4, 1, 3, 5, 1, 1, 4], [0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 1, 5, 3, 7, 6, 7, 4, 2, 6, 5, 4, 7, 7, 4, 5, 6, 2, 4, 7, 6, 7, 3, 5, 1, 7, 2], [0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1, 5, 3, 1, 4, 0, 4, 0, 2, 0, 0, 1, 1, 2, 1, 3, 6, 6, 7, 1, 5, 5, 5, 1, 5, 6], [0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 5, 3, 1, 2, 2, 3, 0, 0, 4, 5, 5, 7, 4, 7, 7, 3, 2, 5, 1, 2, 7, 3, 1, 3, 0], [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 1, 5, 3, 1, 2, 4, 1, 7, 0, 6, 1, 0, 3, 2, 1, 1, 7, 7, 1, 3, 2, 0, 1, 7, 4, 3], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 7, 0, 1, 6, 3, 6, 6, 0, 7, 4, 0, 7, 4, 5, 4, 5, 1, 6, 5, 5, 1, 7, 4, 0, 5, 0], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 7, 0, 1, 6, 3, 6, 6, 0, 7, 4, 0, 7, 4, 5, 4, 5, 1, 6, 5, 5, 1, 7, 4, 1, 2], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 4, 6, 2, 3, 6, 3, 4, 0, 6, 5, 5, 6, 5, 5, 6, 0, 4, 3, 6, 3, 2, 6, 4, 1, 0, 5]];
G := List(M, row -> List(row, conv));
C := GeneratorMatCode(G, F);
Print("longitud ", WordLength(C), " dimension ", Dimension(C), "\n");
t := Runtime();
dmin := MinimumDistance(C);
Print("distancia minima (GUAVA) = ", dmin, " ; esperada 20 ; tiempo ", Runtime() - t, " ms\n");
if dmin = 20 then Print("VERIFICADO\n"); else Print("NO COINCIDE\n"); fi;
QUIT;
