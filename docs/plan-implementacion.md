# Plan de implementación: responder las tres preguntas

> **Versión 1, 2026-11-23.** Fuente de verdad para implementar. `protocolo-separacion-topologica-tc.md`
> y `weber-implementation-plan.md` son anexos: si contradicen este documento, prevalece este.
> Todo lo que aquí figura como decisión ya está tomado; no hay que volver a preguntarlo.

## 0. Para el modelo que implementa

- **TDD estricto** (regla del usuario): cada paso empieza con un test que falla.
- Antes de editar, explorar los símbolos con CodeGraph (`codegraph_explore`).
- Seguir el orden de §5. Cada paquete de trabajo (WP) termina con `ctest` en verde y su
  condición de "hecho cuando" verificada.
- **No hacer:**
  - ampliar la exactitud del motor trilineal;
  - seguir con los tubos de cancelación de Weber (P5/P6);
  - borrar código "en espera";
  - usar las máscaras de referencia para construir el árbol o elegir ramas;
  - presentar un número de nodos menor como mejora de calidad.
- Todo resultado lleva su identidad: caso, campo, parámetros, commit y versión.
  Ante un fallo de construcción o un caso no evaluable se escribe la fila con su estado; no se
  omite.

## 1. Ideas clave

1. **El ruido domina el árbol.** LiST caso 1 da 546 878 nodos con HU crudo, y casi todos son
   ruido. La topología se calcula sobre un **campo de análisis** sin ruido (gaussiano o BM4D).
2. **Un subárbol es un umbral conectado.** La región de una estructura brillante cuya rama cuelga
   de una silla de valor `s` es la componente conexa de `{f ≥ s}` que la contiene. El árbol no
   segmenta mejor que un umbral conectado. Lo que aporta es enumerar todas esas regiones sin
   semilla, decir en qué valor se fusiona cada una con su vecina y organizarlas en jerarquía.
3. **El tronco es contexto.** La rama raíz recorre todo el rango de HU y contiene aire, grasa y
   tejido blando. Por eso seleccionarla marca casi todo el volumen. Los candidatos a estructura
   son las ramas laterales y los subárboles.
4. **Hace falta una barrera.** A y B, con HU parecido, solo se separan si el mejor camino entre
   ellas (el paso) baja de su intensidad típica por más que el ruido. Si no hay barrera, ningún
   motor las separa: es una propiedad de la imagen.
5. **Polaridad.** Las estructuras brillantes respecto a su entorno se analizan con el árbol de
   supernivel (split, sobre `f`). Las oscuras, con el de subnivel (join, sobre `−f`).
6. **Las estructuras finas mueren primero.** Costillas, vasos y esófago tienen poca persistencia y
   poco volumen; cualquier simplificación las borra antes que al resto.

## 2. Las tres preguntas y lo que producen

| Pregunta | Qué mide | Resultado |
|---|---|---|
| **P1 Representación:** ¿cuánto de cada estructura captura la jerarquía? | Techo de Dice frente al número de ramas, por campo (crudo, gaussiano, BM4D) y criterio (persistencia, volumen, hipervolumen) | Figura 1: curvas por grupo de estructura. Tabla de techos a 64 ramas |
| **P2 Separabilidad:** ¿qué pares con HU parecido se separan, y se puede predecir? | Índice `s` (y `z`) por par; relación de `z` con el techo y la fuga | Figura 2: matriz de `z` por pares (crudo frente a BM4D). Figura 3: `z` frente a techo y fuga |
| **P3 Navegación (simulada):** ¿qué aporta el árbol frente al umbral conectado? | Mejor subárbol único frente a uniones (`k*`); recall@k de las ramas sugeridas frente a ramas al azar | Figura 4: recall@k. Tabla de ganancia por uniones |

Hipótesis:
- **H1a:** reducir el ruido sube el techo a igual número de ramas.
- **H1b:** volumen o hipervolumen superan a la persistencia.
- **H1c:** las estructuras compactas superan a las finas.
- **H2a:** `z` se correlaciona con el techo y, en sentido inverso, con la fuga; con `s ≤ 0`, el par
  no se separa con 64 ramas o menos.
- **H2b:** reducir el ruido sube `s` en tejido blando, salvo en barreras más finas que el filtro.
- **H3:** las uniones y el descubrimiento sin semilla aportan sobre el umbral conectado.

En la versión discreta, la igualdad entre el mejor subárbol con semilla y el umbral conectado
oráculo es exacta. Es un **test**, no un hallazgo.

## 3. Alcance

| Estado | Componentes |
|---|---|
| Dentro | TC; contour tree trilineal (visor); join/split discretos (evaluación por lotes); campo de análisis; TF por rama; revelado; exportación de subárbol; TotalSegmentator; CT-ORG y LiST para desarrollo y casos |
| Retirado | Mapper y grafo de Reeb del **visor médico** (WP0). Se conservan en las superficies de enseñanza (`src/app/Application.cpp`, `src/topology/Mapper.cpp`) |
| Congelado | Exactitud del motor trilineal; incertidumbre GPU (solo documentar); tubos de cancelación P5/P6 |
| En espera | RM (BraTS, MRA); cuencas por gradiente; random walker; consultas por desacuerdo; VR / híbrido; cohortes externas salvo TotalSegmentator; estudio con lectores. No borrar ni desarrollar |

## 4. Arquitectura y artefactos

```
dataset/TotalSegmentator/<id>/ct.nii.gz                    (HU, sin modificar)
dataset/TotalSegmentator/<id>/segmentations/<nombre>.nii.gz (referencias; solo evaluación)
        │
        ▼  tools/research/denoise.py   (Python, offline)
dataset/derived/<id>/field-{raw,gauss<σ>,bm4d<k>}.nii.gz + field-*.json (manifiesto)
        │
        ├─▶ build/topology_eval  (C++, CPU, sin GPU)        → P1, P2, P3
        │      results/<run>/{structures,pairs,discovery,fields}.csv + run.json
        │      ▼ tools/research/figures.py → results/<run>/figures/*.pdf
        │
        └─▶ build/topology_lab --ct-file … --analysis-field …  (visor: casos y navegación)
```

- `dataset/` ya está en `.gitignore`. Añadir `results/`.
- Los CSV y figuras finales que vayan a la tesis se copian aparte; no se versionan datos de
  pacientes.

### Decisiones técnicas tomadas

1. **El campo de análisis sustituye a `MedicalVolume::density` en la fase 1.** Lo usan el árbol,
   la consulta, la clasificación GPU y la TF.
   - Motivo: `trilinearProductionTree`, `TrilinearField` y `VolumeRenderer::topology` leen
     `density`, y la consulta de rama exige el mismo campo con el que se construyó el árbol
     (`TrilinearContourTree.hpp`).
   - La caché trilineal ya distingue campos, porque su clave incluye los bytes de `density`
     (`src/medical/TrilinearCache.cpp`).
   - Fase 2 (opcional, después de WP5): conservar el HU original en una textura aparte para el
     corte de referencia.
2. **La reducción de ruido se hace offline, en Python**, y escribe un NIfTI con la misma afín.
   C++ no implementa BM4D.
3. **La evaluación por lotes usa árboles join/split discretos** (*union-find* con 6-conexidad)
   sobre el campo de análisis, no el motor trilineal.
   - Motivo: decenas de TC completas, y el motor trilineal aún no está validado a esa escala.
   - Se contrasta con el trilineal en cajas pequeñas (WP3, test de concordancia).
   - La 6-conexidad es más conservadora que la trilineal (conecta menos): documentarlo y medirlo.
4. **Referencias:** TotalSegmentator para evaluar y CT-ORG para depurar. Las máscaras de
   TotalSegmentator se generaron con asistencia de un modelo y revisión experta: son una
   referencia, no una verdad absoluta.
5. **Entorno Python:** crear un entorno con micromamba (como el de TTK en el README), con Python
   3.11 o 3.12 y `numpy`, `scipy`, `nibabel`, `bm4d`, `pandas` y `matplotlib`. El Python 3.14 del
   sistema no tiene `nibabel` ni `bm4d`, y `bm4d` podría no tener binarios para 3.14. Fijar
   versiones en `tools/research/environment.yml`.

## 5. Paquetes de trabajo (en orden)

```
WP0 ─▶ WP1 ─▶ WP2 ─▶ WP3 ─▶ WP4
                │             ▲
                └──▶ WP5 ─────┘ (los casos de WP6 usan WP2 y WP5)
```

### WP0: retirar Mapper y Reeb del visor médico

- **Archivos:**
  - `src/app/MedicalView.cpp`: selector "Algorithm"; los modos son `0` Mapper, `1` merge,
    `2` split, `3` Reeb y `5` trilineal;
  - `src/app/MedicalRegions.cpp` (deduplicación de Mapper);
  - `src/app/BasinView.cpp` (opción "Reeb graph" del selector);
  - el parseo de `--medical-mode` en `src/main.cpp`;
  - `tools/TopologyAudit.cpp` (llama a `volumeReebGraph` y `volumeMapper`);
  - `src/medical/MedicalTopologyCache.cpp`.
- **Pasos:**
  1. Ocultar Mapper y Reeb del selector médico y del visor de cuencas.
  2. La CLI debe rechazarlos con un mensaje explícito, igual que ya rechaza
     `--medical-mode contour`.
  3. **No renumerar los modos**: las claves de caché y los tests dependen de ellos.
  4. `volumeMapper` y `volumeReebGraph` pueden quedarse en `VolumeTopology.hpp` si no estorban.
     El audit deja de llamarlos.
- **Tests primero:**
  - la CLI rechaza `mapper` y `reeb` con su mensaje;
  - el selector médico ofrece exactamente trilineal, merge y split (extender `MedicalUiTests.cpp`
    o `TrilinearViewerSmoke.py`);
  - la superficie de enseñanza sigue funcionando (`topology_invariants`).
- **Hecho cuando** `ctest` pasa y ningún flujo médico permite elegir Mapper o Reeb.

### WP1: cargar casos de TotalSegmentator

- **Antes de programar**, descargar y comprobar a mano la estructura real del dataset:
  - ¿TC y carpeta `segmentations/` con una máscara binaria por estructura?
  - ¿Hay un `meta.csv` con un reparto oficial?
  - espaciado, licencia y versión (v1: 1204 TC y 104 estructuras; la v2 amplía la lista).

  Registrarlo en `tools/research/README.md`. No asumir nada que no se haya visto.
- **Nuevo módulo** `include/topology/medical/ReferenceCase.hpp` y `src/medical/ReferenceCase.cpp`:

  ```cpp
  struct ReferenceStructure { std::string name; std::vector<unsigned> sourceIds; }; // ordenados, únicos
  struct ReferenceCase {
    MedicalVolume volume;                     // density = campo (crudo o análisis)
    std::vector<ReferenceStructure> structures;
    std::string ctPath, ctSha256;
  };
  ReferenceCase loadReferenceCase(const std::filesystem::path &ct,
      const std::filesystem::path &segmentationDir, const std::vector<std::string> &names,
      const std::optional<std::filesystem::path> &analysisField = {});
  ```

  - Reutilizar `loadResearchSeries(path, ResearchSequence::Ct)` y
    `loadResearchLabels(series, mask)` de `ResearchSeries.hpp`, que ya verifican dimensiones y
    afín.
  - `loadMedicalVolume` no sirve aquí: solo reconoce los nombres y etiquetas 0–6 de CT-ORG y
    LiST.
  - Guardar las máscaras como IDs fuente ordenados, no como volúmenes densos.
  - Si dos máscaras se solapan, contarlo y reportarlo; no resolverlo en silencio.
  - Una máscara vacía o ausente se marca "no evaluable" con el motivo.
- **Lista de estructuras:** `tools/research/structures.json`, con nombre exacto del diccionario y
  grupo (compacta, vaso, fina, hueso, pulmón).
  - Empezar con 15–25: hígado, bazo, riñones, páncreas, vesícula, aorta, vena cava, esófago,
    tráquea, algunas costillas, algunas vértebras, pulmones o lóbulos, corazón.
  - La polaridad **no** se escribe a mano. Se calcula (§6) y se registra.
- **Tests primero:**
  - ida y vuelta sintética: escribir un TC y dos máscaras con `writeResearchMask`, cargarlos y
    obtener los mismos IDs;
  - una afín distinta se rechaza;
  - una máscara vacía queda como "no evaluable";
  - el solapamiento se reporta.
- **Hecho cuando** `topology_eval --list <caso>` imprime, por estructura, vóxeles, mediana del
  campo y polaridad.

### WP2: campo de análisis

- **Script `tools/research/denoise.py`:**

  ```
  denoise.py --ct ct.nii.gz --method raw|gauss|bm4d [--sigma-mm 1.0] [--bm4d-factor 1.0]
             [--quantize 0|0.25|1] --out field.nii.gz
  ```

  - Copiar la cabecera de entrada (afín bit a bit) y escribir `float32`.
  - **Gaussiano en mm:** σ por eje = `σ_mm / espaciado_eje`, con el espaciado tomado de las
    normas de las columnas de la afín. Si la afín tiene cizalla notable, abortar con un mensaje:
    no aproximarlo en silencio.
  - **Estimación del ruido σ̂**, en la región `−200 ≤ HU ≤ 200` (tejido blando):
    - `σ̂_axis = 1.4826 · MAD(f(x) − f(x+e_axis)) / √2`, calculado en un eje del plano y en z;
    - registrar ambos y usar el menor;
    - es una estimación robusta, no la verdad: el ruido de TC está correlacionado y no es
      estacionario;
    - no estimarlo en el aire exterior, que suele estar saturado.
  - **BM4D:** `sigma = bm4d-factor · σ̂`.
  - **Cuantización opcional:** 0,25 HU es diádico, así que la conversión exacta a racional es
    trivial. Solo se activa si el WP2 mide que el motor trilineal es demasiado lento con
    decimales.
  - **Manifiesto `field-*.json`:** método, parámetros, σ̂ por eje, sha256 de entrada y salida,
    tiempo, memoria pico y versiones de los paquetes.
- **C++, opción `--analysis-field <nifti>`** en `topology_lab` y `topology_eval`:
  - verificar que dimensiones y afín coinciden con el TC (tolerancia de 0,001 en la afín, como
    las etiquetas en `loadMedicalVolume`);
  - sustituir `density`;
  - registrar en la interfaz y en la salida que el campo activo no es HU crudo, mostrando el
    nombre del manifiesto;
  - añadir también `--ct-file <nifti>` para abrir un TC suelto de TotalSegmentator sin la
    convención de nombres de CT-ORG.
- **Tests primero:**
  - Python: el gaussiano con espaciado anisótropo da la anchura física esperada ante un impulso;
    un volumen constante sigue constante; la afín de salida es idéntica a la de entrada;
    `--method raw` es una copia bit a bit;
  - C++: un campo con afín distinta se rechaza; con `--analysis-field`, el árbol se construye
    sobre ese campo y la clave de caché cambia;
  - un fantoma ruidoso de dos esferas tiene muchos menos nodos críticos tras el gaussiano.
- **Medición obligatoria** en un caso de CT-ORG y uno de TotalSegmentator: nodos críticos, ramas,
  tiempo y RAM pico (`/usr/bin/time -v`) del árbol trilineal con campo crudo, gaussiano y BM4D.
  - Si con decimales el tiempo se dispara, probar `--quantize 0.25` y documentar.
  - Medir también el tiempo de BM4D en una TC completa.
- **Hecho cuando** existe `docs/validation/campo-analisis.md` con esa tabla y la interfaz muestra
  qué campo está activo.

### WP3: núcleo de evaluación (C++, CPU)

- **Nuevo módulo** `include/topology/medical/TopologyEvaluation.hpp` y
  `src/medical/TopologyEvaluation.cpp`, con el ejecutable `tools/TopologyEval.cpp` (target
  `topology_eval`, registrado en `CMakeLists.txt` y compilable con `TOPOLOGY_BUILD_VIEWER=OFF`).

**3a. Árbol de mezcla discreto con jerarquía de ramas.**
- Barrido de los vóxeles por `(valor, índice)`: descendente para supernivel (polaridad +) y
  ascendente para subnivel (polaridad −).
- *Union-find* con 6-conexidad. Por componente se guardan: máximo (o mínimo), número de vóxeles
  y suma de valores, para obtener el volumen y el hipervolumen `Σ|f − s|` relativo a la silla.
- **Regla del mayor** según el criterio. Al fusionarse dos componentes en la silla `s`, sobrevive:
  - **persistencia:** el de extremo más alto;
  - **volumen:** el de más vóxeles;
  - **hipervolumen:** el de mayor `Σ(f − s)`.

  La rama que muere guarda su medida en ese instante y su padre (la rama que sobrevive).
  Empates: menor índice del extremo.
- **Dueño exclusivo:** cada vóxel pertenece a la rama de su componente en el momento de
  insertarse.
- **Monotonía (test):** la medida de muerte de una hija es menor o igual que la de su padre en los
  tres criterios. Así, podar con un umbral τ deja siempre una jerarquía conexa por arriba.
- **Niveles:** en lugar de valores de τ, usar un número objetivo de ramas
  `M ∈ {8, 16, 32, 64, 128, 256, 512, 1024}`, con τ = M-ésima medida más grande entre las ramas
  no raíz (como el auto-presupuesto de 64 grupos de `MedicalView::receiveResult`).
- **Bloques a nivel M:** cada rama superviviente más todas sus descendientes podadas. Es una
  partición disjunta del volumen, y la raíz (el tronco) es un bloque más.

**3b. Techo de Dice** (por estructura, nivel, criterio y campo).
- Para la estructura `R` y cada bloque `Bᵢ`: `nᵢ = |Bᵢ|` y `tᵢ = |Bᵢ ∩ R|`.
- Ordenar por `tᵢ/nᵢ` de mayor a menor (empate: ID de rama) y calcular
  `max_prefijo 2Σt / (|R| + Σn)`, incluido el prefijo vacío.
- `k*` = longitud del prefijo óptimo más corto.
- Mejor subárbol único: sumar `t` y `n` hacia arriba en la jerarquía y tomar el máximo
  `2t / (|R| + n)` sobre los nodos.
- Calcular también la fuga de la máscara del techo hacia cada estructura vecina del par
  (`|M ∩ B| / |B|`).

**3c. Índice de separabilidad** (por par, en un solo barrido por polaridad).
- **Núcleo** `Ā`: la máscara erosionada 1 vóxel con 6-conexidad. Si queda vacío, "no evaluable".
- **Polaridad de una estructura:** el signo de la mediana del campo en el núcleo menos la mediana
  en una capa exterior de 3 vóxeles. Solo se comparan pares con la misma polaridad.
- **Nivel:** `ℓ = min(mediana f(Ā), mediana f(B̄))`, sobre el campo orientado por la polaridad.
- **Paso `p`:** valor del barrido en que algún vóxel de `Ā` y alguno de `B̄` quedan por primera
  vez en la misma componente.
  - Cada componente guarda el pequeño conjunto de IDs de estructura cuyos núcleos contiene.
  - Al unir dos componentes, cada par nuevo registra `p`.
  - Para unas 25 estructuras el costo extra es despreciable.
- **Índice:** `s = ℓ − p` y `z = s / σ̂`, con σ̂ tomado del manifiesto del campo.
- Reportar además `s` con el cuantil 0,25 en vez de la mediana, como sensibilidad.

> **Enmienda (2026-11-23, tras el primer caso real).** El paso de "primer contacto entre
> cualquier vóxel de los núcleos" queda dominado por lo más brillante que hay dentro de las
> máscaras: vasos con contraste (aorta de 326 HU en una angio-TC) y hueso cortical.
>
> En `s1372` casi todos los pares daban `p > ℓ`, por ejemplo hígado–bazo con `s = −26`. El
> valor negativo medía el brillo del vaso, no la barrera.
>
> **Definición principal (paso de mayorías):**
> - **Coherencia:** `coh_A` es el valor del barrido en que una sola componente contiene por
>   primera vez al menos la mitad del núcleo de A.
> - **Paso:** `p_maj` es el valor en que una componente contiene a la vez al menos la mitad de
>   ambos núcleos.
> - **Índice:** `s = min(coh_A, coh_B) − p_maj`. Siempre es ≥ 0 y vale 0 cuando no hay barrera
>   por debajo del nivel en que ambos bultos existen. Los vóxeles brillantes aislados (ruido) no
>   lo inflan, porque la coherencia exige la mayoría conectada.
>
> **Definición secundaria (la original):** se conserva como `pass_first`, `s_first`, `s_q25`
> y `z_first` en `pairs.csv`.
>
> **Tests:**
> - un vaso que atraviesa dos órganos da `p_first = 150` y `s = 0`;
> - vasos internos con una barrera de 40 HU dan `s = 20`;
> - muestras brillantes aisladas no adelantan la coherencia.
- **Pares candidatos:**
  - medianas a 30 HU o menos de distancia (fijo a priori);
  - superposición en proyección de al menos el 10 % en la dirección AP o en la lateral.

  La superposición es `|proy(A) ∩ proy(B)| / min(|proy(A)|, |proy(B)|)` en 2D, sobre el eje de
  vóxel más alineado con el eje del paciente. Reportar también cuál está delante.
  Se escriben **todos** los pares, con una columna `candidato`.

**3d. Umbral conectado oráculo.**
- Semilla: el vóxel de `R` con mayor distancia BFS (6-conexa) al exterior; empate, menor ID.
- En un único barrido *union-find*, seguir la componente de la semilla con su tamaño y su número
  de vóxeles de `R`, evaluar el Dice al cerrar cada valor y quedarse con el máximo.
- **Test:** coincide exactamente con el mejor subárbol que contiene la semilla.

**3e. Descubrimiento recall@k.**
- A nivel M = 64: sugerencias = las k ramas no raíz con mayor volumen de subárbol (y, aparte, con
  mayor persistencia), con `k ∈ {5, 10, 20, 50}`.
- Una estructura cuenta como descubierta si algún subárbol sugerido tiene Dice ≥ 0,5 con ella.
- Línea base: k ramas al azar, con semilla fija y 100 repeticiones (media y desviación).

**Salida:**
- `structures.csv`: caso, campo, polaridad, criterio, M, τ, ramas, estructura, `|R|`, techo,
  `k*`, mejor subárbol, umbral oráculo, estado.
- `pairs.csv`: caso, campo, A, B, polaridad, medianas, `ℓ`, `p`, `s`, `s_q25`, σ̂, `z`,
  superposición AP y lateral, delante, candidato, estado.
- `discovery.csv`.
- `fields.csv`: nodos y ramas por campo y tiempos.
- `run.json`: commit, parámetros, hashes, tiempos y RAM pico.

**Tests primero** (fantomas en memoria, sin datasets):
1. Dos bloques de valor 100 separados por una barrera de 40: `p = 40` y `s = 60` exactos.
2. Bloques que se tocan sin barrera: `s ≤ 0`.
3. Los bloques particionan el volumen en cada M (las sumas dan N) y el número de ramas no crece
   al subir τ.
4. Monotonía de la medida de muerte en los tres criterios.
5. El techo de Dice por prefijos coincide con la fuerza bruta sobre todos los subconjuntos (≤ 12
   bloques aleatorios, semilla fija).
6. Umbral oráculo = mejor subárbol con semilla (igualdad exacta).
7. Invertir `f` intercambia los resultados de join y split.
8. Mismo input → CSV idénticos byte a byte.
9. **Concordancia con el trilineal** en un fantoma de unos 24³ sin caras ambiguas: las regiones
   de subárbol en las sillas coinciden con `trilinearProductionTree` y `selectNative`. Donde
   difieran por conectividad, documentar el caso con un fantoma mínimo.
10. Presupuesto: `N = 54·10⁶` vóxeles sintéticos debe caber en la RAM declarada (medirlo en un
    benchmark, no en ctest).

**Hecho cuando** dos o tres casos reales producen CSV reproducibles, con el tiempo y la RAM
registrados en `run.json`.

### WP4: experimentos y figuras (Python)

- **`tools/research/run_eval.py`:** recorre `cases-dev.txt` o `cases-test.txt`, genera los campos
  que falten (con caché por sha256), ejecuta `topology_eval` y reúne los resultados en
  `results/<run-id>/`.
- **Reparto:** 10 pacientes de desarrollo y 40 de prueba, separados por paciente. Si el dataset
  trae un reparto oficial, tomar ambos de su parte de evaluación o documentar la elección. Las
  listas se versionan.
- **Elegir parámetros solo con desarrollo:**
  - gaussiano: σ ∈ {0,5; 1; 2} mm;
  - BM4D: factor ∈ {1; 1,5}.

  Criterio: mayor mediana del techo a M = 64 (empate: el parámetro más suave). **Congelar** en
  `params-frozen.json` antes de abrir los casos de prueba.
- **`tools/research/figures.py`:**
  - F1: techo frente a M, por grupo, con líneas por campo × criterio (mediana e IQR entre
    pacientes);
  - F2: matriz de `z` por pares (mediana entre pacientes), crudo frente a BM4D;
  - F3: `z` frente a techo y fuga, con AUC para predecir "techo ≥ 0,7 y fuga ≤ 0,1";
  - F4: recall@k, sugeridas frente a azar;
  - F5: nodos por campo.
- **Estadística:** diferencias pareadas por paciente, con IC por bootstrap de pacientes (10 000
  remuestreos, semilla fija). No mezclar grupos de estructuras en un único ranking.
- **Hecho cuando** `run_eval.py` y `figures.py` regeneran todas las figuras desde cero con un
  solo comando.

### WP5: navegación en el visor

- **Tronco como contexto:**
  - la rama raíz (`parent < 0`) se dibuja en gris con la etiqueta "contexto";
  - un clic sobre ella informa del rango de valores en vez de seleccionar todo el volumen;
  - un botón explícito permite seleccionarla si de verdad se quiere;
  - se excluye de las sugerencias.

  Archivos: `src/app/MedicalBranches.cpp`, `src/app/MedicalView.cpp` (`select`) y
  `src/app/MedicalTrilinear.cpp`.
- **Ancho de rama ∝ log(volumen del subárbol)** en el árbol 2D (`src/topology/GraphLayout.cpp` y
  el dibujo de cintas en `src/graphics/Renderer.cpp`), usando `TrilinearBranchMeasures`.
- **Panel de sugerencias:** las top-k ramas por volumen o persistencia al nivel de detalle
  actual. Un clic selecciona la rama y salta al corte. Usa la misma definición que 3e.
- **Exportar el subárbol:**
  - `TrilinearExploration::selectNative(branch, true)` da índices de la caja; pasarlos a IDs
    fuente sumando el desplazamiento de la caja;
  - escribir con `writeResearchMask` (`ResearchSeries.hpp`), construyendo el `ResearchSeries`
    del TC con `loadResearchSeries(ctFile, ResearchSequence::Ct)`;
  - guardar al lado un JSON con la identidad del análisis.
- **Tests primero:**
  - un clic en el tronco no selecciona el volumen;
  - las sugerencias excluyen la raíz y son deterministas;
  - exportar y recargar conserva los IDs fuente y la afín;
  - el ancho es monótono con el volumen.
- **Hecho cuando** el recorrido sugerencia → subárbol → TF → exportación → recarga funciona en un
  caso real y en `MedicalUiTests`.

### WP6: casos cualitativos

- 3–4 casos: tórax (costillas y pulmón), abdomen (riñones frente a hígado y bazo), una lesión de
  LiST y un caso donde la separación **falla**.
- Cámara fija mediante la CLI (`--frames N --screenshot`). Tres vistas por caso: original, foco y
  dos materiales con TF por rama.
- Cada figura lleva un manifiesto: caso, campo, nivel, ramas e IDs.
- **Hecho cuando** cada figura se regenera con un comando.

## 6. Definiciones (referencia rápida)

| Término | Definición |
|---|---|
| Campo `f` | Campo de análisis (crudo, gaussiano o BM4D), orientado por la polaridad (`f` o `−f`) |
| Polaridad | Signo de la mediana del núcleo menos la mediana de la capa exterior de 3 vóxeles |
| Núcleo `Ā` | Máscara erosionada 1 vóxel con 6-conexidad |
| Coherencia `coh_A` | Valor del barrido en que una componente contiene por primera vez ≥ 50 % de `Ā` |
| Paso `p(A,B)` (principal) | Valor del barrido en que una componente contiene ≥ 50 % de `Ā` y ≥ 50 % de `B̄` |
| `s`, `z` (principal) | `s = min(coh_A, coh_B) − p ≥ 0`; `z = s / σ̂` (σ̂ del TC crudo, para todos los campos) |
| `p_first`, `s_first` | Definición original: primer contacto entre núcleos (maximin entre conjuntos); `s_first = min(med f(Ā), med f(B̄)) − p_first` |
| σ̂ | `1.4826·MAD(diferencias vecinas)/√2` en tejido blando; el menor entre los ejes medidos |
| Bloques a nivel M | Partición del volumen: cada rama superviviente más sus descendientes podadas |
| Techo de Dice | Máximo sobre prefijos ordenados por `tᵢ/nᵢ` de `2Σt / (|R| + Σn)` |
| `k*` | Bloques del prefijo óptimo más corto |
| Umbral oráculo | Mejor Dice de la componente de `{f ≥ t}` que contiene la semilla interior |
| recall@k | Fracción de estructuras con Dice ≥ 0,5 en alguna de las k ramas sugeridas |
| Tamaño práctico | M = 64 ramas visibles, el mismo presupuesto que usa el visor |

## 7. Lista de comprobación antes de empezar

- [ ] La rama de trabajo compila y `ctest` está en verde (hay cambios sin commit en
      `topology-tesis`: confirmarlos o guardarlos antes).
- [ ] Entorno Python creado (`tools/research/environment.yml`) e importando `bm4d` y `nibabel`.
- [ ] TotalSegmentator descargado (al menos 10 casos de desarrollo) y estructura verificada
      (WP1).
- [ ] `results/` añadido a `.gitignore`.

## 8. Riesgos

| Riesgo | Mitigación |
|---|---|
| El trilineal es lento con un campo con decimales | Medirlo en WP2; cuantizar a 0,25 HU si hace falta; la evaluación por lotes no depende de él |
| BM4D lento, pesado o con licencia restrictiva | Medirlo en WP2; el gaussiano es la alternativa; revisar la licencia antes de redistribuir |
| La 6-conexidad discreta difiere del trilineal | Test de concordancia en WP3; documentar el sesgo (separa algo más) |
| Los vasos con contraste "pegan" órganos (`s ≤ 0` en fase portal) | Es un resultado de P2; reportarlo por fase si hay metadatos |
| El suavizado borra barreras finas | Es justo lo que mide H2b; no se esconde |
| Volver a ampliar el alcance | Todo lo nuevo pasa a "en espera" salvo que responda P1–P3 |

## 9. Estado de implementación (2026-11-23)

| WP | Estado | Dónde |
|---|---|---|
| WP0 | Hecho | `MedicalModes.hpp`: lista única de modos médicos. Mapper y Reeb se retiraron del visor médico y de cuencas, con mensaje en la CLI. Por petición del usuario (2026-11-23) el selector ofrece: **Contour tree (trilinear, Weber)** (5), **Contour tree (TTK, PL)** (4, `--medical-mode contour`), Merge tree (1) y Split tree (2). El audit cubre merge, split y contour tree. Tests `medical_mode_invariants`, `medical_cli` y `medical_cache_invariants` |
| WP1 | Hecho | `ReferenceCase.hpp` (`loadReferenceCase`, `applyAnalysisField`, `loadMedicalSource`); `topology_eval --list`; `tools/research/structures.json`; verificación del dataset en `tools/research/README.md` |
| WP2 | Hecho (falta la tabla de tiempos) | `tools/research/denoise.py` (BM4D por bloques en z); `--analysis-field` y `--ct-file` en `topology_lab` y `trilinear_production`; la cabecera del visor muestra el campo activo. Tabla en `docs/validation/campo-analisis.md` |
| WP3 | Hecho | `TopologyEvaluation.hpp` y `tools/TopologyEval.cpp`; tests 1–9 (el 8 en `TopologyEvalCli.py`; el 9 en `topology_evaluation_trilinear_agreement`) |
| WP4 | Código hecho; corrida de desarrollo en curso | `make_split.py`, `run_eval.py`, `select_params.py`, `figures.py`; tests en `tools/research/tests` |
| WP5 | Hecho | `BranchNavigation.hpp`: tronco como contexto, sugerencias, ancho log-volumen y exportación de subárbol. Visor: guarda del tronco, botón explícito, panel de sugerencias, exportación y aristas de contexto en gris. CLI: `--select-suggestion K --export-subtree`. Verificado en GPU (NVIDIA): `trilinear_viewer_smoke` y `medical_ui_tests`. Caso real CT-ORG 8: caja de 3,8 M vóxeles con gauss1, 88 722 nodos, 73 s, 4 GB; la sugerencia 1 fue grasa retroperitoneal (rama de mínimo, −91 HU de mediana) |
| WP6 | Hecho (cortes); DVR manual | `qualitative.py` y `qualitative-cases.json`: 4 casos de desarrollo, uno de ellos de fallo. Las capturas DVR se hacen con `build/topology_lab --ct-file … --analysis-field … --select-suggestion K --frames N --screenshot` |

**Notas de entorno:**
- La aplicación y los tests con OpenGL se ejecutan con `prime-run` (NVIDIA RTX 4060), por
  ejemplo `prime-run ctest` o `prime-run build/topology_lab …`. Mesa en la iGPU Intel agota la
  memoria compilando el shader DVR. El arranque imprime el renderer de OpenGL para comprobarlo.
- `weber_material_reproduction` falla desde el refactor `9a5b8cf`, que dejó de escribir sus
  capturas. Weber está congelado por este plan.
- **Campo que conserva bordes: TGV de segundo orden en GPU** (`tools/research/tgv.py`,
  `denoise.py --method tgv`), que sustituye a BM4D por decisión del usuario (2026-11-23).
  - BM4D: solo CPU, ~10 min por TC, licencia no comercial.
  - TGV: ~1,5 min por TC en la RTX 4060, sin escalonado.
  - BM4D queda **en espera**. Sus dos campos ya calculados se conservan, y el comando para
    completarlo está en `tools/research/README.md`.
- **CPU:** las corridas por lotes usan como máximo 12 de los 16 núcleos (`taskset -c 0-11`).

## 10. Referencias esenciales

Weber et al. 2007 (TVCG 13(2), *Topology-controlled volume rendering*); Carr, Snoeyink y Axen
2003 (contour trees); Carr, Snoeyink y van de Panne 2004 (simplificación por medidas
geométricas); Pascucci et al. 2004 (descomposición en ramas); Edelsbrunner, Letscher y Zomorodian
2002 (persistencia); Correa y Ma 2008 (TF por tamaño) y 2009 (espectro de oclusión); Kniss et al.
2002 (TF multidimensionales); Lindholm et al. 2010; Viola et al. 2004; Bruckner et al. 2006;
Tierny et al. 2018 (TTK); Lukasczyk et al. 2021 (simplificación localizada); Maggioni et al. 2013
(BM4D); Wasserthal et al. 2023 (TotalSegmentator); Rister et al. 2020 (CT-ORG).
