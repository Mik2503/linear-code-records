# prueba_guava.g
# Prueba de instalacion de GAP 4 + paquete GUAVA.
# Ejecutar en modo no interactivo (ver GAP.md para el comando exacto).

Print("=== Prueba GAP + GUAVA ===\n");
Print("Version de GAP: ", GAPInfo.Version, "\n");

ok := LoadPackage("guava");
Print("LoadPackage(\"guava\") -> ", ok, "\n");

if ok = true then
    Print("Version de GUAVA cargada: ", InstalledPackageVersion("guava"), "\n");

    # --- Codigo de Golay binario ---
    C := BinaryGolayCode();;
    d1 := MinimumDistance(C);;
    Print("MinimumDistance(BinaryGolayCode()) = ", d1, " (esperado 7)\n");

    # --- Codigo de Hamming ---
    H := HammingCode(3, GF(2));;
    d2 := MinimumDistance(H);;
    Print("MinimumDistance(HammingCode(3, GF(2))) = ", d2, " (esperado 3)\n");

    # --- Codigo aleatorio [40,20] sobre GF(8), con tiempo ---
    t0 := Runtime();;
    R := RandomLinearCode(40, 20, GF(8));;
    d3 := MinimumDistance(R);;
    t1 := Runtime();;
    Print("MinimumDistance(RandomLinearCode(40,20,GF(8))) = ", d3, "\n");
    Print("Tiempo (ms, CPU GAP) = ", t1 - t0, "\n");

    # --- Resumen final para parseo facil ---
    Print("RESULTADO_GOLAY=", d1, "\n");
    Print("RESULTADO_HAMMING=", d2, "\n");
    Print("RESULTADO_RANDOM40_20_GF8=", d3, "\n");
    Print("TIEMPO_MS_RANDOM40_20_GF8=", t1 - t0, "\n");
else
    Print("ERROR: GUAVA no se pudo cargar.\n");
fi;

Print("=== Fin de la prueba ===\n");
