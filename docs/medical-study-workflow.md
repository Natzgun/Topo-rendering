# Ejecutar el análisis comparativo sin desarrollar más herramientas

**El flujo básico T3–T5 ya está implementado.** Puedes seleccionar una lesión,
comparar topología / intervalo HU / HU con componente conexa, medir correspondencia
y exportar una sesión con varios casos. Esto prepara el piloto; no demuestra que
la topología sea mejor ni sustituye acordar el protocolo con la asesora.

## 1. Cargar un caso y fijar el dominio

```sh
# Sustituir /ruta/a/LiTS por la carpeta real del dataset.
prime-run ./build/topology_lab --ct --ct-dir /ruta/a/LiTS \
  --ct-case 8 --field hu --medical-mode trilinear
```

El modo trilineal comienza con preview: ajustar **Domain / ROI...**, luego
**Compute tree**. Para comenzar con PL, usar `--medical-mode contour`.
No hace falta comparar los seis algoritmos para responder la pregunta sobre ramas.

**Case...** permite ver/recargar otros casos del mismo dataset. Se admiten `.nii`
y `.nii.gz` en estas disposiciones:

- `volume/volume-N` + `segmentations/segmentation-N` (LiTS).
- `volume-N` + `segmentation-N` (LiTS, carpeta plana).
- `volume-N` + `labels-N` (CT-ORG).

Sin `--ct-case`, se prefiere 8 si existe; en caso contrario, el primer caso
completo. Una petición explícita de un caso ausente falla: no se usa otro paciente
silenciosamente. Los IDs se identifican por nombres, no por orden de directorio.

Mantener la misma caja en los tres métodos. Si la caja se obtiene de una etiqueta,
el export lo declara como ROI asistida; no es localización automática.

## 2. Elegir semilla y referencia de evaluación

1. En **Explore... → Regions together**, cerrar el popup y hacer clic en una
   muestra CT dentro de la lesión. Esto también fija la semilla del análisis.
2. Abrir **ANALYSIS → Analyze...**. La semilla aparece en **índices originales
   del CT**, base cero. Se puede introducir otra y pulsar **Set study seed**.
3. En **Reference and measurements**, elegir la etiqueta: **2 para tumor en
   LiTS**. Pulsar **Build 3D reference from seed**.

La referencia es **una componente 6-conexa de la etiqueta en el CT original**.
No es solo el corte actual ni todos los tumores de etiqueta 2. Dos lesiones
etiquetadas conectadas se consideran una componente; esa definición operacional
no equivale necesariamente a una lesión clínica.

Construir la referencia no modifica la selección. Los selectores HU no reciben
las etiquetas y la selección topológica tampoco se recorta con ellas.

## 3. Capturar el resultado topológico

1. Crear/refinar la unión de ramas con [Regions together](medical-region-selection.md),
   o seleccionar una rama individual. Mantener la semilla inicial acordada.
2. En **Analyze...**, pulsar **Evaluate current selection** para inspeccionar
   las métricas, o **Capture current result** para guardarlas como una fila.
3. Declarar si se usaron anotaciones/métricas para ajustar la selección.
   La casilla viene marcada por precaución; desmarcarla solo si corresponde al
   protocolo realmente seguido.

Si se mide interacción, construir la referencia **antes** del ensayo. Pulsar
**Start / restart trial**, cerrar la ventana si tapa el CT, realizar la tarea y
capturar al terminar. Se registra tiempo hasta la captura y número de ediciones
de selección; no se cuentan todos los clics, gestos, cambios de cámara o TF.
Sin iniciar ensayo, el tiempo exportado es `null`, no cero.

Las filas capturadas son instantáneas: ajustes posteriores no las sobrescriben.

## 4. Comparar HU global y HU con conectividad

En **Seed and HU comparators**, fijar un intervalo inclusivo y pulsar:

- **Show HU interval:** todas las muestras de la caja dentro del intervalo.
- **Show HU + connected:** solo la componente 6-conexa del intervalo que contiene
  la semilla. Si la semilla no pertenece al intervalo/máscara, el resultado es vacío.

Evaluar/capturar cada método. Usar la misma semilla, dominio e información inicial.
El intervalo y la semilla aplicados quedan registrados aunque después se editen
los campos sin volver a aplicar. No basta con activar **Highlight scalar band**:
ese control sigue siendo un resaltado visual independiente.

**Restore regional selection** vuelve a la unión topológica guardada; los
comparadores no la borran. Para una selección individual, capturarla antes de
aplicar el comparador y volver a escogerla después si se necesita.

El DVR de los comparadores usa las muestras HU nativas y la máscara de pertenencia.
La topología conserva su interpolante PL/trilineal, registrado en el export.
La comparación cuantitativa se hace en los mismos centros de muestras nativas,
no sobre píxeles de la imagen renderizada.

## 5. Leer las métricas correctamente

| Campo | Interpretación |
|---|---|
| Coverage (full lesion) | Fracción de la componente de referencia completa recuperada |
| Purity | Fracción de la selección que pertenece a esa referencia |
| Dice | Solapamiento con la referencia completa |
| External | Muestras seleccionadas fuera de esa referencia |
| Lesion inside domain | Fracción de la referencia que está en la caja/máscara analizada |
| Within-domain coverage | Cobertura respecto a la parte dentro del dominio; cero si no hay referencia dentro |

Si el dominio corta la lesión, aparece un aviso y **no se reduce silenciosamente
el denominador de la cobertura principal**. La selección vacía tiene cobertura y
Dice cero; pureza no definida (`null` en JSON y celda vacía en CSV).

`External voxel-volume estimate` es conteo × valor absoluto del determinante
de la matriz espacial en mm³. No es integración continua exacta de ramas.
“Externo” no identifica qué tejidos concretos son ni clasifica vasos.
Otros tumores separados con la misma etiqueta cuentan como externos respecto
a la componente de referencia elegida para ese ensayo.

Para juzgar selectividad, comparar tejido externo **a cobertura semejante**,
o cobertura a fuga semejante. No escoger una selección minúscula y concluir
que es mejor solo porque tiene alta pureza.

## 6. Cambiar casos y exportar

1. Capturar las filas necesarias antes de cambiar caso/algoritmo/dominio.
2. **Case...** cambia paciente: se reinician semilla y referencia, pero las filas
   de la sesión permanecen. Cambiar algoritmo/dominio reinicia selección y ensayo;
   la referencia del mismo paciente se conserva para detectar recortes.
3. En **Capture and export**, elegir directorio y pulsar **Export session CSV + JSON**.
   Por defecto se crea una carpeta nueva `out/studies/study-XXXXXX/` con:
   - `results.csv`: una tabla conjunta para todas las filas capturadas.
   - `results.json`: metadatos y selección exacta mediante tramos de índices del recorte.

No se sobrescriben exportaciones anteriores. Se escriben en un directorio temporal
privado y se publican juntas al finalizar. Las filas en RAM se pierden al cerrar:
**exportar explícitamente antes de salir**.

Se registran caso/archivos, SHA-256 del CT+etiquetas+geometría, lesión/semilla,
dominio, método/modelo, parámetros aplicados, IDs de regiones, RLE de selección,
métricas, asistencia declarada, tiempo opcional y notas. CSV protege campos de
texto que podrían ejecutarse como fórmulas; JSON conserva el texto original.

Los controles básicos de cámara, ventana y opacidad se registran, pero esto no
es un guardado completo de escena: no incluye curvas TF locales ni captura de
pantalla. Mantener la apariencia constante o documentar las diferencias.
Guardar el commit/copia de código usada junto con los datos del experimento.
Las rutas y notas se exportan: revisarlas antes de compartir resultados para no
incluir identificadores personales.

## Qué queda por hacer como investigación

- Acordar criterio de éxito, reglas de selección y presupuesto de interacción.
- Ejecutar primero unas pocas lesiones para detectar problemas de protocolo.
- Conservar fracasos y ampliar pacientes antes de generalizar conclusiones.
- Separar comparación de correspondencia de evaluación de facilidad de exploración.

La lectura de referencias 3D, el hash inicial y la exportación recorren datos y
pueden bloquear brevemente la UI en volúmenes grandes. No se ha realizado un
benchmark de rendimiento o validación clínica sobre el dataset real.

## Pruebas y unidades de cambio

```sh
cmake -S . -B build
cmake --build build --target medical_study_tests medical_tests \
  topology_lab medical_ui_tests -j 3
prime-run ctest --test-dir build --output-on-failure \
  -R '^(medical_study_invariants|medical_study_export|medical_invariants|trilinear_viewer_smoke)$'
```

El smoke gráfico requiere `TOPOLOGY_TEST_GPU=ON`. Se comprueban métricas
analíticas, referencia 3D, independencia de etiquetas, recortes/vacíos, CSV/JSON
parseables, selector multi-caso y recorrido de análisis/exportación en seis modos.
La verificación de esta entrega incluye 15 pruebas focalizadas con `prime-run`,
además de compilación completa. Los datos de prueba son sintéticos; no se afirma
todavía un resultado experimental sobre las lesiones reales de LiTS.

Unidades: carga de casos; selectores/métricas/exportador de `MedicalStudy`;
integración del panel y sus pruebas UI. Retirar el panel y sus llamadas permite
conservar interacción regional/caché; retirar el core y sus targets elimina las
métricas/exportación. La carga por caso puede mantenerse independientemente.
Preservar cambios ajenos en archivos compartidos al retirar alguna unidad.
