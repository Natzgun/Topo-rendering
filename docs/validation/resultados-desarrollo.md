# Resultados preliminares: conjunto de desarrollo (dev-v1)

> **10 pacientes de desarrollo**, usados para elegir parámetros. Ninguna cifra de este documento
> es un resultado final: los resultados de la tesis salen del conjunto de prueba (`results/test-v1`),
> que se evalúa con los parámetros congelados aquí.
>
> Para regenerar: `run_eval.py --run-id dev-v1`, `select_params.py` y `figures.py`
> (ver `tools/research/README.md`).

## Parámetros congelados

- `tools/research/params-frozen.json`: **gauss2** (gaussiano con σ = 2 mm). Tuvo la mayor mediana
  del techo a M = 64; las variantes eran σ ∈ {0,5; 1; 2} mm.
- **BM4D queda pendiente.** Solo hay campos BM4D para 1 de los 10 pacientes, así que no se compara
  con el gaussiano, que cubre los 10. El comando para completarlo está en el README.

## P1: representación (techo de Dice, M = 64, criterio volumen; mediana entre pacientes)

| Estructura | crudo | gauss2 |
|---|---|---|
| riñón derecho / izquierdo | 0,71 / 0,57 | **0,76 / 0,75** |
| lóbulo superior izquierdo | 0,61 | **0,73** |
| tráquea | **0,73** | 0,59 |
| aorta | 0,31 | **0,54** |
| bazo | 0,03 | **0,41** |
| hígado, páncreas, vesícula, esófago, suprarrenal | ≤ 0,03 | ≤ 0,03 |
| esternón / costilla derecha 7 | **0,33 / 0,26** | 0,05 / 0,00 |

- **H1a (suavizar sube el techo):** se cumple en compactas (+0,07, IC 95 % [0,03; 0,12]), pulmón
  (+0,08) y vasos (+0,04). Falla en hueso (−0,10 [−0,16; −0,05]) y en estructuras finas
  (−0,09), tal como predecía H2b: el filtro borra las barreras finas.
- **H1b (volumen e hipervolumen superan a la persistencia):** se cumple de forma consistente
  (por ejemplo, compactas con gauss2: +0,21 [0,16; 0,25]). La persistencia elige ramas
  brillantes y pequeñas, como el contraste o el ruido.
- **Fallos sistemáticos:** el hígado (0,03) y el páncreas (0,00). Su bulto se fusiona con vasos y
  órganos vecinos sin barrera; véase P2.

## P2: separabilidad (paso de mayorías, enmienda en §3c del plan)

- **AUC de z** para predecir "techo ≥ 0,7 y fuga ≤ 0,1" en pares con la misma polaridad:
  **0,98 con crudo** y **0,92 con gauss2**. El índice topológico, calculado sin las referencias,
  predice qué pares podrá separar la jerarquía.
- **Pocos pares separables:** solo 11 (crudo) y 18 (gauss2) de unos 1 800 pares cumplen el
  criterio. La mayoría de pares de tejido blando tienen z ≈ 0: no hay barrera por debajo de su
  nivel típico.
- **Barreras claras:** entre lóbulos pulmonares (cisuras) y entre la tráquea y el pulmón, sobre
  todo con gauss2 (F2).
- **Definición original (primer contacto):** con ella casi todos los pares daban s < 0 por los
  vasos con contraste dentro de las máscaras; de ahí la enmienda. Se conserva como `s_first` en
  `pairs.csv`.

## P3: navegación

- **Uniones frente a un solo subárbol:** las uniones apenas aportan. La ganancia es +0,005 en
  compactas y +0,05 en pulmón: en la mayoría de casos, el techo es un único subárbol (`k*` = 1).
- **Mejor subárbol frente al umbral conectado oráculo:** depende del grupo.
  - En hueso con crudo, el subárbol supera al oráculo por +0,14 [0,08; 0,21].
  - En compactas con gauss2, por +0,04 [0,01; 0,08].
  - En pulmón, vasos y estructuras finas, el oráculo gana (−0,06 a −0,08), porque puede detenerse
    a mitad de un arco y el subárbol no.
- **Descubrimiento sin semilla (recall@k, M = 64):** con gauss2 y k = 10 es 0,12, frente a 0,03
  de ramas al azar; con k = 50, 0,18 frente a 0,14. Las sugerencias por volumen superan al azar
  en k pequeño, pero el recall absoluto es bajo. La mayor parte de las ramas grandes son tejido
  de contexto (grasa, músculo), no órganos de referencia.

## Lectura para la tesis

1. **El contour tree no segmenta órganos de tejido blando con contraste** (hígado y páncreas)
   porque no existe una barrera escalar. Es una propiedad de la imagen (H2), medible con z antes
   de construir ninguna jerarquía.
2. **Donde sí hay barrera,** el árbol encuentra la estructura como un solo subárbol, sin semilla:
   riñones, lóbulos, tráquea, aorta y bazo con suavizado.
3. **El suavizado es un compromiso medible:** mejora las compactas y los pulmones y degrada el
   hueso y las estructuras finas.

**Siguiente paso:** confirmar todo lo anterior en el conjunto de prueba (40 pacientes) con crudo
frente a gauss2.
