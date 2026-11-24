# Resultados: conjunto de prueba (test-v1)

> **40 pacientes de prueba** de TotalSegmentator v2.0.1 small (reparto fijado a priori en
> `tools/research/make_split.py`).
>
> - Campos: TC crudo y **gauss2**, el parámetro congelado en desarrollo antes de abrir estos
>   casos (`params-frozen.json`).
> - BM4D: no se evaluó (en espera).
> - Árboles: de mezcla discretos con 6-conexidad (`topology_eval`).
> - Estadística: diferencias pareadas por paciente, con IC 95 % por bootstrap (10 000 remuestreos).
>
> Para regenerar todo:
> `run_eval.py --cases tools/research/cases-test.txt --fields raw,gauss2 --run-id test-v1` seguido
> de `figures.py --run results/test-v1`. Las figuras quedan en `results/test-v1/figures/`.

## P1: ¿cuánto de cada estructura captura la jerarquía? (F1)

Mediana entre pacientes del techo de Dice a M = 64 ramas, promediando las estructuras de cada grupo:

| Campo / criterio | Compactas | Vasos | Finas | Hueso | Pulmón |
|---|---|---|---|---|---|
| crudo / persistencia | 0,04 | 0,07 | 0,01 | 0,07 | 0,34 |
| crudo / volumen | 0,18 | 0,23 | 0,25 | 0,14 | 0,47 |
| crudo / hipervolumen | 0,16 | 0,12 | 0,25 | **0,33** | 0,47 |
| gauss2 / persistencia | 0,02 | 0,01 | 0,01 | 0,10 | 0,41 |
| gauss2 / volumen | **0,25** | 0,22 | 0,22 | 0,08 | **0,53** |
| gauss2 / hipervolumen | 0,23 | 0,17 | 0,24 | 0,22 | 0,52 |

- **H1a (reducir ruido sube el techo): se confirma solo en parte.**
  - Mejora en compactas: +0,07 [0,05; 0,09] con volumen.
  - Mejora en pulmón: +0,04 [0,02; 0,06].
  - Empeora en hueso: −0,04 [−0,07; −0,01] con volumen y −0,08 [−0,11; −0,05] con hipervolumen.
  - Empeora en estructuras finas: −0,07 [−0,11; −0,04] con volumen.

  El gaussiano borra barreras finas (H2b). Esto motiva un campo que conserve bordes, TGV.
- **H1b (volumen e hipervolumen superan a la persistencia): se confirma.** Las mejoras son
  significativas en todos los grupos salvo hueso con volumen; por ejemplo, compactas con gauss2:
  +0,21 [0,18; 0,23].
- **H1c (las compactas superan a las finas):** no se cumple de forma general. Los riñones y los
  pulmones salen bien, pero el hígado y el páncreas quedan cerca de 0: su bulto se une a vasos y
  a órganos vecinos sin barrera.

## P2: ¿qué pares se separan, y se puede predecir? (F2, F3)

- **AUC de z** para predecir "techo ≥ 0,7 y fuga ≤ 0,1": **0,935 con crudo** y **0,926 con
  gauss2**. El índice se calcula con el árbol y los núcleos, nunca con las máscaras completas ni
  con los techos.
- **La mayoría de pares de tejido blando tienen z ≈ 0,** porque no hay barrera bajo el nivel de
  sus bultos. **Se separan** los que tienen una barrera física: cisuras entre lóbulos, la pared
  de la vía aérea y la grasa perirrenal.

## P3: ¿qué aporta el árbol frente al umbral conectado? (F4)

- **Uniones frente a un solo subárbol:** las uniones aportan poco. La ganancia es de +0,006 en
  compactas y de +0,05 a +0,06 en pulmón. Casi siempre basta un subárbol (`k*` = 1).
- **Mejor subárbol frente al umbral conectado oráculo, que necesita semilla:**
  - con crudo, el subárbol gana en hueso (+0,11 [0,07; 0,14]), en compactas (+0,02) y en vasos
    (+0,03);
  - el oráculo gana en pulmón y en estructuras finas (de −0,04 a −0,10), porque puede cortar a
    mitad de un arco.
- **Descubrimiento sin semilla (recall@k a M = 64, campo gauss2):** con k = 10, 0,12 frente a
  0,03 al azar; con k = 20, 0,16 frente a 0,07. Supera al azar, pero el recall absoluto es bajo:
  muchas ramas grandes son tejido de contexto (grasa, músculo), no órganos de referencia.

## Conclusión para la tesis

1. **El índice z resuelve en buena parte P2.** Antes de interactuar con el árbol ya se sabe qué
   pares de estructuras con HU parecido puede separar: AUC 0,93 en 40 pacientes.
2. **Donde hay barrera, el árbol entrega la estructura como un subárbol, sin semilla:**
   riñones, lóbulos y tráquea. **Donde no la hay** (hígado y páncreas en fase con contraste),
   ningún motor basado en el escalar la separa. Es una propiedad de la imagen, no del algoritmo.
3. **El campo de análisis es un compromiso medible:** el gaussiano ayuda en compactas y pulmón y
   perjudica hueso y estructuras finas. El siguiente experimento es TGV, que conserva bordes.

**Limitaciones:**
- Las referencias de TotalSegmentator se generaron con ayuda de un modelo.
- El árbol de la evaluación es discreto (6-conexidad). Coincide con el trilineal donde el paso
  está alineado con la rejilla (test 9).
- Cada ID se trata como un paciente.
- Hay fases de contraste mezcladas, sin metadato de fase.
