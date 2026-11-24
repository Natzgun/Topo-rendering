# Piloto offline: CT-ORG, MRA_IXI_HH y cuencas persistentes

`research_ingest` comprueba la geometría, registra la señal original y, bajo demanda, ejecuta un barrido 3D de cuencas persistentes. El programa **no puntúa pacientes** ni modifica los archivos fuente. Es la ruta offline de [RM-1/RM-2](protocolo-separacion-topologica-tc.md#7-reparto-para-agentes-y-límites-de-uso), todavía separada del visor.

## Repetir la comprobación local

Compilar con los módulos TTK `ttkMorseSmaleComplex` y `ttkTopologicalSimplificationByPersistence`. Indicar la versión o revisión instalada en `TOPOLOGY_TTK_BUILD_ID`; el programa no la deduce. Sin esos módulos sigue funcionando la ingestión, pero `--basins-box` falla explícitamente.

```sh
cmake -S . -B build -DTOPOLOGY_TTK_BUILD_ID=1.4.0 # Cambiar si tu instalación es otra.
cmake --build build --target research_ingest
qa=$(mktemp -d)
./build/research_ingest ct dataset/CT-ORG/volume/volume-0.nii.gz \
  CT-ORG local ct-qa integration \
  --labels dataset/CT-ORG/segmentations/labels-0.nii.gz \
  --slice 40 "$qa/ct.ppm" > "$qa/ct.json"

mra=$(printf '%s\n' dataset/MRA_IXI_HH/imagesTr/IXI012*.nii.gz)
labels=$(printf '%s\n' dataset/MRA_IXI_HH/cow_seg_labelsTr/IXI012*.nii.gz)
./build/research_ingest mra "$mra" MRA_IXI_HH local mra-qa integration \
  --calibration-box 100 100 0 215 285 100 \
  --labels "$labels" --label-units-mm \
  --slice 18 "$qa/mra.ppm" > "$qa/mra.json"
printf 'Comprobaciones en %s\n' "$qa"
```

- **CT-ORG:** el control de ingestión conservó la señal HU bit a bit y el corte de `512×512×75` se inspeccionó con el contorno superpuesto. El cargador del visor ya reconoce `volume/volume-N` con `segmentations/labels-N`; usar `--ct --ct-dir dataset/CT-ORG --ct-case 0`.
- **MRA_IXI_HH:** se inspeccionó un corte nativo del volumen `313×385×100` con sus contornos vasculares. Esta máscara no declara unidades espaciales pero comparte dimensiones y sform con la imagen en mm. `--label-units-mm` permite el valor ausente y **aun así exige coincidencia física**. La caja de ejemplo es de integración, no una configuración congelada. La etiqueta vascular no es referencia de un saco aneurismático; este caso tampoco reemplaza a un FLAIR tumoral.
- **FLAIR:** usar `flair IMAGE COLECCIÓN EDICIÓN SUJETO integration --zero-background` sólo si la edición documenta fondo cero. Añadir `--channel N` (índice desde cero) para el canal documentado de un NIfTI 4D. Se selecciona sin interpolar al leer, no se reescribe un NIfTI 3D. Los hashes registran el archivo, los centros decodificados y el campo normalizado. La invariancia ante ganancia/desplazamiento se verifica en los centros del soporte de calibración; conservar ceros al aplicar un desplazamiento sólo al primer plano no es una transformación afín de la imagen completa. Por diseño los niveles de fondo y bordes de preprocesamiento pueden verse afectados en el relieve. No había un caso FLAIR en los datos locales; se probó con un fantoma multicanal.

Los contornos son para control de orientación, no entran en la normalización, el gradiente ni la partición. No compartir archivos de pacientes ni salidas con rutas privadas. Antes de pasar a evaluación, verificar por separado edición/licencia, regla de referencia y partición por sujeto; el manifiesto de ingestión no los certifica.

## Barrer cuencas en un fantoma

Añadir `--basins-box X0 Y0 Z0 X1 Y1 Z1 --positive X Y Z` a la invocación de ingestión. Las coordenadas son índices nativos; el límite alto de la caja es exclusivo. Con `--negative X Y Z` se registra la primera escala **ensayada** que absorbe esa marca. Para MRA la caja de calibración sigue siendo un argumento separado del ROI de análisis.

El JSON registra `q ∈ {0, 0.02, 0.05, 0.10}`, umbral efectivo, orden de TTK, identificación del campo y propuestas por `[ID inicial, longitud]` en índices fuente (`x` varía más rápido). La máscara anterior al veto se guarda explícitamente como tal. Si la marca negativa coincide con el propietario de la positiva, ese nivel se marca vetado; no se borra un solo centro para simular separación. `first_marked_leak: null` no certifica una frontera; ver las marcas y `constant_field` para distinguir ausencia de ensayo y abstención.

Añadir `--export-masks DIRECTORIO_NUEVO` para exportar las propuestas no vetadas como NIfTI binarios en la rejilla fuente. El JSON registra ruta, huella y estado `unreviewed_proposal`. Los ceros fuera del ROI significan «no evaluado». No se exporta una máscara para un campo constante o un paso vetado.

El núcleo conserva los miembros disjuntos e interfaces por caras físicas para el futuro visor. Además del fantoma de tres pozos, la lámina de contraste separó dos interiores de señal igual; al quitarla, el método se abstuvo. La exportación se comprobó al recargar un fantoma con recorte, reflexión, cizalla y espaciado anisótropo, y en cajas pequeñas de CT-ORG y MRA_IXI_HH. Falta el fantoma saco–vaso, el DVR/materiales y la evaluación con referencia independiente.

Para navegar cortes y contactos, con la variable `mra` del ejemplo:

```sh
./build/topology_lab --basin-view "$mra" --basin-sequence mra \
  --calibration-box 100 100 0 215 285 100 --basin-box 100 150 14 132 182 24
```

Pulsa **Compute basins**, selecciona un interior y usa **Contact** para previsualizar un vecino en el corte de mayor contacto. **Pin slice** evita saltos automáticos; **Contours** permite volver a la señal sin contornos. Añadir o deshacer modifica únicamente la selección provisional.
