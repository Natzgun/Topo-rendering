# Campo de análisis: medición (WP2)

La topología se calcula sobre un **campo de análisis** con menos ruido. El visor y
`topology_eval` lo cargan con `--analysis-field`; el campo sustituye a `MedicalVolume::density`
y el visor conserva el HU original para las lecturas.

## Métodos

| Método | Implementación | Costo por TC completo (~24–42 M vóxeles) | Estado |
|---|---|---|---|
| crudo | HU sin cambios | – | referencia |
| gauss σ | `scipy.ndimage.gaussian_filter`, σ en mm por eje | ~6 s, CPU, 0,8 GB | línea base; **gauss2 congelado** en desarrollo |
| **TGV de segundo orden** | `tools/research/tgv.py`: primal-dual (Chambolle–Pock) en PyTorch/CUDA, α₁ = c·σ̂, α₀ = 2α₁, 500 iteraciones | **97 s** por TC de 24 M vóxeles en la RTX 4060, sin bloques; 1,5 GB de RAM en el host | **método principal que conserva bordes** (sustituye a BM4D) |
| BM4D | binario cerrado `bm4d`, por bloques en z | ~10 min, ~13 hilos de CPU, 4–7 GB; la llamada completa se quedó sin memoria a 22 GB | **en espera** (lento, solo CPU, licencia no comercial) |

**Ruido estimado σ̂** (1,4826·MAD de las diferencias vecinas en tejido blando, el menor de los
ejes), mediana entre casos: crudo ≈ 19–20 HU; tras gauss0.5 ≈ 18,8; gauss1 ≈ 7,5; gauss2 ≈ 4,0;
BM4D (factor 1 / 1,5) ≈ 7,2 / 5,4 (un solo caso).

**TGV:**
- σ̂ baja de 18,9 a 4,6 HU en s1372 con c = 1.
- **Convergencia,** en un recorte de 128³ frente a 2000 iteraciones:

  | Iteraciones | Diferencia media | Percentil 99 |
  |---|---|---|
  | 100 | 0,51 HU | 2,4 HU |
  | 300 | 0,18 HU | 1,1 HU |
  | 500 | 0,10 HU | 0,7 HU |

  500 iteraciones quedan muy por debajo del ruido residual.
- **Por qué TGV y no TV:** TV produce escalonado (mesetas). Los tests calibrados de
  `tools/research/tests/test_tgv.py` lo demuestran:
  - en una rampa limpia con α = 200, TV se desvía 18 HU, con un 41 % de pasos planos;
  - TGV, en la misma rampa, se desvía 2 HU y no tiene pasos planos.

  La mutación "TGV → TV" hace fallar esos tests.
- **Por qué no redes neuronales (RED-CNN, Noise2Sim) ni NLM:**
  - las redes requieren entrenamiento o adaptación de dominio: TotalSegmentator no es TC de baja
    dosis, está remuestreado y mezcla escáneres;
  - pueden alucinar o borrar bordes, justo lo que mide P2;
  - no dan garantías sobre extremos ni barreras;
  - NLM conserva la textura, que es la fuente de los puntos críticos espurios.
- **El campo solo sirve para la topología.** El visor conserva el HU original para las lecturas.

## Árbol trilineal exacto según el campo

`tools/research/measure_trilinear.py`, con 4 hilos de núcleo en la CPU. Las cajas son nativas e
idénticas para cada campo; los tiempos son comparables solo dentro de una misma caja.

| Caja | Campo | Nodos | Segundos |
|---|---|---|---|
| TotalSegmentator s1372, abdomen 64³ | crudo | 82 984 | 30,7 |
| | gauss0.5 | 87 774 | 75,6 |
| | gauss1 | 29 682 | 19,0 |
| | **gauss2** | **4 758** | **2,9** |
| | BM4D ×1 | 31 133 | 21,4 |
| | BM4D ×1,5 | 18 472 | 14,1 |
| TotalSegmentator s1372, abdomen 96³ | crudo | 259 275 | 102,3 |
| | gauss1 | 90 974 | 60,0 |
| | BM4D ×1 | 102 088 | 71,9 |
| CT-ORG 8, caja renal 128×96×96 | crudo | 189 594 | 64,9 |
| | gauss1 | 24 642 | 16,3 |

**Observaciones:**
- **Los decimales no frenan el motor exacto.** Con valores no enteros el árbol se construye
  igual o más rápido, porque tiene muchos menos nodos. No hace falta cuantizar (`--quantize`).
- **gauss0.5 es contraproducente.** Apenas reduce ruido (σ = 0,33 vóxeles) y rompe los empates
  enteros del HU, así que produce más nodos y tarda más que el crudo.
- **El tamaño del árbol cae de forma brusca con el suavizado:** gauss2 tiene 17 veces menos nodos
  que el crudo en la misma caja.
- **Los árboles discretos de la evaluación por lotes** se miden en `results/*/fields.csv` (F5).
  En el TC completo de s1372, el crudo tiene 1,93 M máximos frente a 0,11 M con gauss2.
- **La RAM pico** del árbol trilineal la domina la carga del TC completo (0,3–1,7 GB). El árbol
  en sí, en estas cajas, ocupa menos de 0,3 GB. La aceptación de WP5 se midió en la caja renal
  CT-ORG 8 de 3,8 M vóxeles con gauss1: 88 722 nodos, 73 s y 4 GB.

## Lo que mostró la evaluación (P1)

En prueba (40 pacientes), el techo de Dice a M = 64 de **gauss2** frente al crudo:
- mejora en compactas (+0,07 [0,05; 0,09]) y en pulmón (+0,04 [0,02; 0,06]);
- empeora en hueso (−0,04 a −0,08) y en estructuras finas (−0,07 con volumen).

El gaussiano borra las barreras finas. Eso motiva un método que conserve bordes: TGV.
`docs/validation/resultados-desarrollo.md` tiene los detalles.
