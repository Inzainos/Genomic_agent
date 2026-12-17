---
title: "Una señal amplia, no un diagnóstico: contar pares de genes desviados separa muchos tumores, pero no demuestra el mecanismo regulatorio"
subtitle: "Evaluación de una aplicación genómica de la *Shadow Node Theory* en {{TOTAL}} muestras de tejido humano"
author: "Elán Zainos Corona · Fractal Core Research, Tlaxcala, México · ORCID 0009-0009-9125-253X"
date: "Borrador para revisión del autor, 15 de diciembre de 2026"
lang: es
---

## Resumen

**Antecedentes.** Varios métodos leen la enfermedad en la relación entre genes y atribuyen el resultado a la red que los une. Esa atribución debe probarse contra la misma red mal conectada. Aquí lo hacemos con una aplicación genómica de la *Shadow Node Theory* (SNT), que propone que la enfermedad aparece cuando un gen regulador (hub) pierde el control de sus genes blanco (satélites). El puntaje es simple: cuántos pares hub-satélite, de 50, tienen una razón de expresión fuera de lo normal.

**Métodos.** Analizamos {{TOTAL}} muestras públicas de tejido en cinco fuentes, con 12 cánceres de TCGA, 9 grupos externos de cáncer, estudios de próstata y páncreas, y 18 grupos de enfermedades que no son cáncer. Cada muestra se comparó con controles de su mismo estudio, con validación cruzada. Probamos una lista curada (SNT) y otra elegida con datos de TCGA, cada una contra 1,000 redes revueltas. Después añadimos tres pruebas del mecanismo: separar los tumores por el estado de mutación de TP53, medir al hub por el conjunto de sus satélites y entrenar la referencia en varios laboratorios a la vez. Los criterios principales se escribieron antes de calcular cada resultado.

**Resultados.** La lista SNT separó tumor de tejido sin tumor en TCGA (AUC medio {{tcga_snt}}) y fuera de TCGA ({{cptac_snt}}). Fue débil en próstata ({{prost_snt}}) y páncreas ({{panc_snt}}), y parcial en enfermedad intestinal ({{ibd_snt}}) y en otros nueve grupos ({{dis_snt}}; {{piel}} en piel y {{resto_snt}} en los demás). Con un corte que deja a lo más 5 % de los controles por encima, detectó en promedio {{det_tcga}} de los tumores en TCGA y {{det_cptac}} fuera, pero solo {{det_ibd}} de los casos en intestino, {{det_prost}} en próstata y {{det_panc}} en páncreas. Revolver las conexiones dio casi lo mismo en cuatro de cinco fuentes; la excepción, intestino (p = {{ibd_p}}), no se repitió en nueve grupos nuevos (p = {{dis_p}}). La lista elegida con datos superó a la curada en todas las fuentes, por {{ganancia_min}} a {{ganancia_max}} de AUC. Una referencia de otros laboratorios no funcionó. Tres pruebas más tampoco rescataron el mecanismo: separar los tumores por el estado de mutación de TP53 (D = {{mut_d}} contra {{mut_azar}} al azar; p = {{mut_p}}), medir al hub por el conjunto de sus satélites (de {{act_intestino_dentro}} a {{act_intestino}} al cambiar de laboratorio) y entrenar en varios laboratorios a la vez, que mejoró el traslado hasta {{lab_nuevos}} sin alcanzar el criterio.

**Conclusiones.** Contar pares desviados da una señal amplia de alteración del tejido: fuerte en muchos cánceres y parcial en otras enfermedades. No demuestra pérdida de control regulatorio, ni al separar los tumores por mutación ni al leer al hub a través de sus satélites; exige controles del mismo laboratorio y no sirve todavía como diagnóstico. Detectar bien no basta para probar el mecanismo que inspiró el método.

**Palabras clave:** expresión génica; redes de regulación; cáncer; enfermedad inflamatoria intestinal; controles negativos; reproducibilidad.

## Introducción

Muchos métodos buscan enfermedad en la relación entre genes y no en cada gen por separado. Comparar dos genes de la misma muestra tiene una ventaja práctica: parte de la variación técnica se cancela. Los clasificadores por pares [1] y los análisis de rangos dentro de una red [2] usan esa idea.

La *Shadow Node Theory* (SNT) es un modelo general, propuesto por el autor de este artículo, sobre cómo un nodo con más ventaja acumulada subordina a otro [3]. Se formuló para países, plataformas y otros sistemas, no para genes. Aquí evaluamos una aplicación genómica de esa idea, que añade una hipótesis biológica: cada hub mantiene a sus satélites en una proporción estable, y la enfermedad se ve cuando esa proporción se rompe. No ponemos a prueba la teoría general ni su ley matemática. La hipótesis genómica tiene dos partes que conviene separar:

1. **Detección:** los pares desviados distinguen tejido enfermo de tejido de control.
2. **Mecanismo:** lo hacen *porque* hub y satélite están conectados.

La primera puede cumplirse sin la segunda. Venet y colaboradores mostraron que la mayoría de las firmas de genes tomadas al azar también se asocian con la evolución del cáncer de mama [4]. Un tumor altera miles de genes, así que casi cualquier lista puede parecer informativa. Por eso la prueba relevante no es solo si el puntaje separa, sino si separa mejor que los mismos genes mal conectados.

Aquí evaluamos ambas partes en cinco fuentes de datos, con criterios escritos de antemano. Aportamos tres cosas:

- **Un mapa de alcance:** dónde separa el puntaje y dónde no, en cáncer y en otras enfermedades, con media, mínimo y máximo.
- **Una prueba del mecanismo:** la misma red con las conexiones revueltas, y la repetición en otras enfermedades del único resultado que la favoreció.
- **Una prueba de uso:** qué pasa con un corte estricto y con la referencia de otro laboratorio.

El resultado se resume en una frase: es una señal amplia de alteración del tejido, no un diagnóstico ni una prueba de que el hub perdió el control.

## Métodos

### Datos

Usamos solo datos públicos y sin identificación personal (Tabla 1). De TCGA [5], a través del Genomic Data Commons (GDC) [6], tomamos los 12 proyectos con más de 30 muestras de tejido sin tumor: {{controles_tcga}} de esas muestras, 1,200 tumores para elegir pares y otros 1,200, de pacientes distintos, para probarlos. La validación externa en cáncer usó CPTAC-3 [7] y REBC-THYR [8]. De GEO [9] tomamos tres estudios de próstata [10, 11; GSE201284], siete de enfermedad inflamatoria intestinal [12–16; GSE165512], cinco de piel, pulmón, corazón y articulación [17–21] y tres de páncreas [22–24].

{{TABLA1}}

Cada persona aportó una sola muestra por grupo. Excluimos estudios que repetían pacientes de otro ya incluido y, en las enfermedades nuevas, los que tenían menos de 20 controles. Por eso GSE16515, con 16, se informa aparte. Dos muestras sin lecturas se descartaron.

Los conteos se convirtieron a transcritos por millón (TPM). Cuando hizo falta, la longitud de cada gen fue la unión de sus exones en GENCODE v25 [25]. En los microarreglos usamos la sonda de mayor intensidad media por gen, elegida sin ver la etiqueta. Un gen ausente de una matriz se trató como dato faltante, nunca como cero, y su par no se contó.

### Puntaje

Para cada par calculamos L = log~2~[(satélite + 0.01) / (hub + 0.01)] y lo estandarizamos con la media y la desviación estándar de los controles. Un par está desviado si |Z| > 2.5. El puntaje es el número de pares desviados, de 0 a 50. La fórmula, el umbral y la constante se fijaron antes de los protocolos y no se movieron. La fórmula en logaritmo sí se adoptó después de explorar muestras de mama de TCGA, donde redujo los falsos positivos frente a la razón sin transformar; por eso mama no cuenta como confirmación. En ese tejido, usar 0.1 o 1 en vez de 0.01 casi no cambió el AUC (0.990 a 0.992).

Los controles se repartieron en cinco grupos, y cada uno se puntuó con una referencia que no lo incluía. El AUC es el promedio de los cinco. En próstata, donde tumor y tejido sin tumor vienen de la misma persona, ambos quedaron en el mismo grupo. En páncreas, donde también hay pacientes con las dos muestras, los grupos no respetaron ese emparejamiento.

### Listas de pares

La lista **SNT** tiene 50 pares curados antes de este estudio. La lista **elegida** sale de TRRUST v2 [26], una base de conexiones regulador-blanco tomadas de la literatura, con {{pares_trrust}} pares utilizables. Tomamos los 50 pares con mayor diferencia entre tumores y controles en TCGA, con máximo cuatro satélites por hub. Al probarla dentro de TCGA, los pares se eligieron siempre sin ver el tejido evaluado ni su pariente más cercano. Para las demás fuentes se congeló una sola lista. Ambas están en la Tabla S1.

### Firmas por enfermedad

El panel original incluye firmas de tres pares para varios cánceres. Una firma es positiva si al menos uno de sus pares se desvía en la dirección esperada. Antes de escribir los protocolos las probamos en 280 tumores de TCGA: 100 de mama y 30 de cada uno de otros seis cánceres. Todos se compararon con 40 muestras de mama sin tumor, porque esa era la única referencia de entonces. Aparte, en los primeros 1,200 tumores de los 12 cánceres, probamos si los Z de los 50 pares permiten reconocer el tipo, con el centroide más cercano y validación cruzada. Ambos análisis son exploratorios. Las muestras del primero no se suman al total de la Tabla 1.

### ¿Importa la conexión?

Para la lista SNT revolvimos los satélites entre los hubs 1,000 veces: los mismos genes, con las conexiones cambiadas. Para la lista elegida revolvimos TRRUST completo y repetimos toda la selección en cada una de las 1,000 redes. El valor p, a una cola, es la proporción de redes con un AUC medio igual o mayor que el real, contando la propia red real. En TCGA añadimos otras dos comparaciones fijadas de antemano: redes de la misma forma con genes al azar de expresión parecida, y los hubs de TRRUST con blancos al azar.

### Referencia de otros laboratorios

Probamos si un banco de tejido de control de varios laboratorios puede sustituir a los controles locales. En cada tejido dejamos fuera un laboratorio y armamos la referencia con uno, dos o más de los restantes, con el mismo peso para cada uno. La varianza sumó la interna y la que hay entre laboratorios. El corte dejaba a lo más 5 % de los controles del banco por encima. Evaluamos una versión sin ajuste y otra en la que 10 controles locales corrigen la media. En intestino lo repetimos con los conteos que NCBI reprocesó con un mismo método.

### Tres pruebas más del mecanismo

Vistos los resultados anteriores añadimos tres análisis. Cada uno tiene su protocolo escrito antes de calcular, pero ya conociendo todo lo demás.

**Mutación de TP53.** Si la enfermedad aparece porque el hub pierde el control, un hub roto debería soltar a sus satélites más que un hub intacto. Tomamos los {{mut_pares}} pares de TP53 de la lista SNT y {{mut_tumores}} tumores con el estado de mutación abierto del GDC, y medimos en cada cáncer la correlación de Spearman entre hub y satélite por separado en los tumores con y sin mutación. D es la caída media de esa correlación con la mutación, y se compara con 1,000 listas de {{mut_pares}} genes al azar. Entraron los cánceres con al menos 15 tumores en cada grupo: {{mut_canceres}} de TCGA para descubrir y {{mut_canceres_conf}} de CPTAC-3 para confirmar.

**La actividad del hub medida por sus satélites.** El ARN de un factor de transcripción dice poco de cuánta proteína activa hay. VIPER [27] lo resuelve leyendo al regulador a través del conjunto de sus blancos. Hicimos una versión simple: el gen se convierte a rangos dentro de cada paciente y la actividad del hub es la suma con signo de sus satélites, dividida entre la raíz del número de satélites. De TRRUST tomamos los {{act_hubs}} hubs con 25 satélites o más medibles, el mínimo que sugiere VIPER, y clasificamos con un discriminante lineal. Las dos preguntas fijadas son distintas a la del resto del artículo: no separan enfermo de control, sino **dos enfermedades del mismo tejido**, en pulmón (adenocarcinoma o escamoso) y en recto o colon (Crohn o colitis ulcerosa). Se aprende en un laboratorio y se prueba en otros. Como control previo, la actividad de TP53 debía detectar su propia mutación con un AUC medio de 0.65 o más y mejor que el ARN de TP53; si no se cumplía, cualquier resultado negativo quedaba como no concluyente.

**Entrenar en varios laboratorios.** Para atacar el cambio de laboratorio probamos cuatro formas de armar la referencia, dejando fuera un estudio de los cuatro conocidos: un solo laboratorio, varios a la vez con el mismo peso, varios con centrado por estudio y esa misma con covarianza diagonal. La que ganara se aplicaba una sola vez a dos estudios de intestino nunca tocados, GSE83687 [28] y GSE166925 [29], descargados después de fijar el protocolo. Para declarar que sirve hacía falta un AUC de 0.70 con el intervalo por encima de 0.50.

### Estadística y orden del trabajo

Los intervalos de 95 % salen de 2,000 remuestreos de pacientes. Corregimos por comparaciones múltiples con el método de Holm, por separado en cada estudio; no hay una corrección para todo el artículo. El protocolo de cada estudio, con sus preguntas y criterios de lectura, se guardó en el repositorio antes de calcular sus puntajes, y los cambios se anotaron como desviaciones. No es un registro externo: los protocolos se escribieron uno tras otro, conociendo los resultados de los estudios anteriores, los seis primeros el mismo día y las tres pruebas del mecanismo en los dos días siguientes. El cáncer de mama se había visto antes del primero, así que no cuenta como confirmación. Los análisis que se añadieron después de ver un resultado se señalan como *post hoc*.

## Resultados

### El puntaje separa tumor de tejido sin tumor en la mayoría de los cánceres

En los 1,200 tumores de prueba de TCGA, el AUC medio fue {{tcga_snt}} con la lista SNT y {{tcga_new}} con la elegida (Figura 1, Tabla 2). Fuera de TCGA, el puntaje separó en los 9 cánceres, con medias de {{cptac_snt}} y {{cptac_new}}. En 11 cánceres de TCGA, la lista SNT también superó a un solo gen de proliferación (PLK1, TOP2A o MKI67), con una ventaja de {{un_gen_min}} a {{un_gen_max}}.

![**Figura 1.** Separación entre enfermos y controles en cada grupo. La línea punteada es el azar (0.5). En TCGA, los pares elegidos nunca vieron el tejido evaluado. CPTAC incluye REBC-THYR (tiroides).](figura1.png)

{{TABLA2}}

La referencia debe ser del mismo tejido: con controles de mama, entre {{mama_min}} % y {{mama_max}} % del tejido sin tumor de otros órganos tuvo al menos un par desviado.

### Próstata y páncreas son puntos débiles

En {{pacientes_prostata}} pacientes de próstata, la lista SNT dio un AUC medio de {{prost_snt}} (IC 95 % {{prost_ic}}). En GSE183019 el intervalo incluyó el azar ({{gse183019_ic}}), y sin sus muestras degradadas el AUC bajó a {{sin_degradadas}}. Los datos sí contenían señal: un solo gen ya conocido, AMACR [30], dio de {{amacr_min}} a {{amacr_max}} en esos mismos estudios (*post hoc*). En páncreas, la lista SNT dio {{panc_snt}} ({{panc_ic}}) en dos estudios de microarreglos, y en uno de ellos, GSE15471, el intervalo incluyó el azar ({{gse15471_ic}}). En CPTAC, con RNA-seq, dio {{cptac_pancreas}}.

### Fuera del cáncer la señal es parcial

En enfermedad inflamatoria intestinal, el AUC medio fue {{ibd_snt}} ({{ibd_ic}}), y {{ibd_sig}} de 9 grupos superaron al azar. El tejido no inflamado de los mismos diagnósticos dio solo {{quieto_recto}} en recto y {{quieto_ileon}} en íleon, lo que sugiere que el puntaje capta sobre todo la inflamación. Un solo gen inflamatorio, S100A8 [31], promedió {{s100a8}} y superó a la lista SNT en {{s100a8_gana}} de 9 grupos.

En piel, pulmón, corazón y articulación, el AUC medio fue {{dis_snt}} ({{dis_ic}}), y {{dis_sig}} de 9 grupos superaron al azar. La media engaña: psoriasis y dermatitis atópica promediaron {{piel}} y los otros seis grupos, {{resto_snt}} (*post hoc*). Un solo gen conocido de cada enfermedad, fijado de antemano, superó a la lista SNT en {{gen_gana}} de los 9. Con la lista SNT, ni intestino ni estas enfermedades alcanzaron el 0.80 que fijamos para decir que el puntaje detecta la enfermedad. La lista elegida llegó a {{dis_new}} en las segundas, también gracias a la piel: los otros seis grupos promediaron {{resto_new}}.

### Con un corte estricto se detecta menos

El AUC resume todos los cortes posibles. Con uno que deje a lo más 5 % de los controles por encima, la detección baja mucho fuera de los cánceres más claros (Tabla 3). Unos cuantos controles con muchos pares desviados bastan para subir el corte: en tiroides de TCGA, con AUC de {{thca_auc}}, quedó en {{thca_corte}} pares y solo se detectó {{thca_detectados}} % de los tumores. Como el corte se fijó con los mismos controles, estas cifras son optimistas. La Tabla S2 da el detalle por grupo.

{{TABLA3}}

### Las firmas por enfermedad no identifican el cáncer

Las firmas por enfermedad se confundieron entre sí (Tabla S3). La de pulmón fue positiva en {{firma_pulmon}} % de los tumores de pulmón, pero también en {{firma_pulmon_otros}} % de los otros cánceres. En las seis firmas, los positivos en cánceres ajenos fueron de {{firma_otros_min}} % a {{firma_otros_max}} %. Además, {{firma_sanos}} % de 73 muestras de mama sin tumor, no usadas en la referencia, dieron positivo a alguna. Parte de la confusión puede venir de usar la referencia de mama en otros órganos.

El conjunto de los 50 pares sí guarda información sobre el tipo: acertó {{tipo_acierto}} % entre 12 cánceres, cuando el azar da {{tipo_azar}} %. Pero cada tumor se comparó con controles de su propio órgano, y eso puede delatar el tejido. No lo tomamos como prueba de que distinga cánceres.

### La conexión entre hub y satélite no explica la detección

Con la lista SNT, las conexiones reales no superaron a las revueltas en TCGA, CPTAC, próstata ni las enfermedades nuevas (Figura 2, Tabla 4). En intestino sí: {{ibd_snt}} contra {{ibd_nula}} (p = {{ibd_p}}; Holm p = {{ibd_holm}}). La ventaja no dependía de un solo estudio, pero bajó de {{vhl_antes}} a {{vhl_despues}} al quitar el par VHL→HIF1A (p = {{vhl_p}}, *post hoc*).

Como ese resultado apareció una sola vez, lo pusimos a prueba en los nueve grupos nuevos, con el criterio escrito antes de calcular. No se repitió: {{dis_snt}} contra {{dis_nula}} (p = {{dis_p}}), ni sin ese par ({{d5_real}} contra {{d5_nula}}; p = {{d5_p}}). Con la lista elegida, la conexión solo mostró una ventaja pequeña en CPTAC ({{cptac_ventaja}} de AUC; p = {{cptac_p}}; Holm p = {{cptac_holm}}), que dejó de distinguirse del azar al quitar páncreas (p = {{cptac_sin_pancreas_p}}, *post hoc*).

Las otras comparaciones en TCGA apuntan a lo mismo. En los primeros 1,200 tumores, sin contar mama, el AUC medio con genes al azar de expresión parecida fue {{azar_media}}, contra {{azar_real}} de la lista SNT (p = {{azar_p}}). Al cambiar los blancos de TRRUST por genes al azar y repetir la selección, fue {{blancos_media}}, contra {{tcga_new}} (p = {{blancos_p}}).

![**Figura 2.** Ventaja de las conexiones reales sobre las revueltas. El punto es el AUC real menos la media de 1,000 redes revueltas. La barra gris llega al percentil 95 de las revueltas: solo un punto más allá de la barra supera al azar (p < 0.05, sin corregir).](figura2.png)

{{TABLA4}}

Un análisis secundario de la correlación tampoco apoyó el mecanismo. La hipótesis predice que hubs y satélites se desacoplan más en el tumor que los pares revueltos. Ocurrió lo contrario: la correlación SNT bajó {{perdida_tcga}} contra {{perdida_tcga_nula}} en TCGA, {{perdida_cptac}} contra {{perdida_cptac_nula}} en CPTAC y {{perdida_prost}} contra {{perdida_prost_nula}} en próstata. En intestino y en las otras enfermedades no se midió.

### Ni separar por mutación ni medir al hub por sus satélites rescatan el mecanismo

Si el mecanismo fuera real, un hub roto debería soltar a sus satélites. No ocurrió. Con el estado de mutación de TP53, la caída media de la correlación fue D = {{mut_d}}, dentro de lo que dan listas de genes al azar (media {{mut_azar}}; p = {{mut_p}}) en el grupo de descubrimiento, y D = {{mut_d_conf}} contra {{mut_azar_conf}} (p = {{mut_p_conf}}) en el de confirmación. Ningún par por separado cumplió el criterio en los dos grupos; el más cercano, TP53→MDM2, pasó en descubrimiento (q = {{mut_mdm2_q}}) y se quedó corto en confirmación (p = {{mut_mdm2_p}}), que tiene pocos casos. Lo que sí cambió con la mutación fue la cantidad del satélite: {{mut_m3}} de los {{mut_pares}} bajaron en ambos grupos. Es decir, la mutación altera a los satélites sin que la pareja se desacople más que un par cualquiera.

Medir al hub por el conjunto de sus satélites, al modo de VIPER [27], tampoco lo rescató, y aquí el resultado es más débil todavía porque el control previo falló: la actividad de TP53 detectó su propia mutación con un AUC medio de {{act_k1}}, justo por debajo del 0.65 exigido, aunque por encima del ARN de TP53 ({{act_k1_rna}}). Por la regla fijada, todo lo negativo que sigue queda como no concluyente. En pulmón, la actividad de los {{act_hubs}} hubs distinguió adenocarcinoma de escamoso en otro laboratorio con un AUC de {{act_pulmon}} (IC 95 % {{act_pulmon_ic}}), pero las redes revueltas llegaron a {{act_pulmon_revuelta}} (p = {{act_pulmon_p}}) y un solo gen, KRT5, a {{act_pulmon_gen}}: esos dos cánceres son tan distintos que la prueba no separa métodos. En recto y colon, distinguir Crohn de colitis ulcerosa pasó de {{act_intestino_dentro}} en el estudio donde aprende a {{act_intestino}} en otros tres (IC 95 % {{act_intestino_ic}}), por debajo de las redes revueltas ({{act_intestino_revuelta}}) y de un solo gen de inflamación, S100A8 ({{act_intestino_gen}}).

Esa caída no es de la pregunta, es del laboratorio. Con validación cruzada dentro de un mismo estudio, la misma medida sí separa dos enfermedades del mismo tejido en los {{act_dentro_grupos}} pares probados, con AUC de {{act_dentro}}: riñón de células claras contra papilar en el extremo alto y miocardiopatía dilatada contra hipertrófica en el bajo. Al cruzar a otro laboratorio se pierde.

### Elegir los pares con datos mejora, aunque no por la conexión

La lista elegida superó a la SNT en todas las fuentes: +{{ganancia_tcga}} en TCGA, +{{ganancia_cptac}} en CPTAC, +{{ganancia_prost}} en próstata, +{{ganancia_ibd}} en intestino, +{{ganancia_dis}} en las enfermedades nuevas y +{{ganancia_panc}} en páncreas (p ≤ {{ganancia_holm}} con corrección; en páncreas, p = {{ganancia_panc_p}} sin corregir, porque esa comparación no se fijó de antemano). Como las redes revueltas alcanzan casi lo mismo tras su propia selección, la mejora parece venir de qué genes se miden y no de cómo se conectan.

### Una referencia de otros laboratorios no basta

Con la referencia y el corte de TCGA aplicados sin ajuste en CPTAC, la lista SNT marcó de {{traslado_min}} % a {{traslado_max}} % del tejido sin tumor en los siete cánceres comparables; en próstata, al menos {{traslado_prost}} %. Un banco de varios laboratorios tampoco lo resolvió (Figura 3). En recto y colon, al pasar de uno a cuatro laboratorios de referencia, los controles marcados por error bajaron de {{banco_sanos_1}} % a {{banco_sanos_4}} %, pero los enfermos detectados también bajaron, de {{banco_enf_1}} % a {{banco_enf_4}} %. El banco se volvió más tolerante, no más preciso. Corregir la media con 10 controles locales dejó los errores en {{local_sanos}} % y la detección en {{local_enf}} %, por debajo del {{propia_enf}} % que se alcanza con los controles propios.

![**Figura 3.** Banco de controles en recto y colon, lista SNT. Si el banco sirviera, la línea de enfermos quedaría muy por encima de la de controles al agregar laboratorios.](figura3.png)

Los datos reprocesados por NCBI con un mismo método tampoco ayudaron. En las mismas muestras y sin ajuste, los controles marcados subieron de {{authors_rectum_colon_sanos}} % a {{ncbi_rectum_colon_sanos}} % en recto y colon, y la detección, de {{authors_rectum_colon_enf}} % a {{ncbi_rectum_colon_enf}} %; en íleon los marcados bajaron de {{authors_ileum_sanos}} % a {{ncbi_ileum_sanos}} %, pero la detección cayó de {{authors_ileum_enf}} % a {{ncbi_ileum_enf}} %. Esto sugiere que la diferencia entre laboratorios nace antes del cálculo: en la toma de muestra, los pacientes o la secuenciación.

Lo que sí ayuda es aprender en varios laboratorios a la vez, en lugar de corregir después. Dejando fuera un estudio, distinguir Crohn de colitis subió de {{lab_m0}} con un solo laboratorio a {{lab_m1}} con varios; centrar por estudio encima de eso aportó menos de 0.01 y no se eligió. En los dos estudios nunca tocados, esa forma dio {{lab_nuevos}} (IC 95 % {{lab_nuevos_ic}}), y por primera vez superó al gen de inflamación por sí solo ({{lab_gen}}), que hasta entonces ganaba siempre. No alcanza el 0.70 que pedía el criterio y el intervalo toca el azar, con {{lab_personas}} personas en total, así que lo leemos como mejora parcial. Con las etiquetas revueltas al entrenar el resultado cae a {{lab_revueltas}}, y el parecido entre los controles de cada laboratorio ({{lab_rho}}) confirma que se parecen sin ser iguales.

## Discusión

El puntaje sirve como señal amplia de que un tejido está alterado, con límites claros (Tabla 5). Separa muchos tumores del tejido sin tumor, dentro y fuera de TCGA. En otras enfermedades la señal es parcial, y en próstata y páncreas es débil.

{{TABLA5}}

Lo que no se sostiene es la explicación. Los mismos genes con las conexiones revueltas separan igual de bien en casi todas las pruebas. Lo más sencillo es pensar que el puntaje mide una alteración amplia de la expresión, en línea con lo descrito para firmas al azar [4]. Eso podría explicar también por qué rinde menos en próstata, en páncreas y en varias enfermedades que no son cáncer, aunque aquí no medimos cuánto cambia cada tejido. Y ayuda a entender por qué las firmas por enfermedad se confunden: si el cambio es amplio, muchos pares se desvían en muchos cánceres.

El resultado de intestino muestra por qué conviene repetir. Aislado, con p = {{ibd_p}} y corrección por comparaciones múltiples, parecía apoyar la hipótesis. La prueba siguiente, con el criterio ya escrito, no lo confirmó.

Las tres pruebas añadidas cierran por dentro las salidas más obvias. Separar los tumores por el estado de mutación de TP53 no hizo aparecer el desacoplamiento, aunque la mutación sí baja a los satélites. Leer al hub por el conjunto de sus satélites, que es como VIPER [27] resuelve que el ARN de un regulador dice poco de su proteína, tampoco lo hizo aparecer, con la salvedad de que ahí el control previo falló por poco y el negativo queda abierto. Y aprender en varios laboratorios a la vez mejoró el traslado sin alcanzar el criterio.

Esto no descarta toda forma de la hipótesis, ni dice nada de la SNT fuera de los genes. Medimos RNA en tejido completo, que mezcla tipos de célula y no mide la actividad de la proteína reguladora. La regulación también depende del tejido, y TRRUST no lo distingue; nuestra versión de la actividad usa esa misma red para todos los tejidos, que es justo lo que VIPER evita. Datos de proteína, de célula única o de perturbación de hubs serían una prueba más directa. Lo que sí se puede decir es que la detección por sí sola no es evidencia del mecanismo.

En la práctica, el puntaje exige controles del mismo tejido y del mismo laboratorio, lo que coincide con lo que se sabe de los efectos de lote [32]. Además, en próstata, en intestino y en la mayoría de las otras enfermedades, un solo gen conocido funcionó mejor. La comparación no es pareja, porque esos genes son propios de cada enfermedad y los pares pretenden ser generales, pero indica cuánta señal dejó sin captar.

El siguiente paso útil no es ajustar la lista hasta que rinda más, sino probarla en condiciones de uso: muestras nuevas de un solo laboratorio, con el corte fijado antes y controles aparte. También habría que comparar enfermedades parecidas entre sí, no solo contra tejido de control; al hacerlo aquí, el límite resultó ser el cambio de laboratorio y no la pregunta. Para eso, lo que apuntó en la dirección correcta fue sumar laboratorios al entrenamiento, no añadir correcciones de normalización encima.

### Limitaciones

- El tejido sin tumor suele ser vecino al tumor y no equivale a tejido de una persona sana [33]. En enfermedades que no son cáncer, los controles a veces vienen de donantes o de cirugías distintas.
- No ajustamos por pureza del tumor, composición celular, edad ni lote. Detectar una biopsia inflamada puede reflejar qué células contiene.
- Los protocolos no se registraron fuera del repositorio y cada uno se escribió conociendo los anteriores.
- El autor del artículo es quien propuso la SNT. No hubo un equipo independiente que repitiera los análisis.
- El corte de 5 % se fijó con los mismos controles que se evalúan, y los intervalos no incluyen la incertidumbre de la referencia.
- Algunos grupos comparten controles o personas, y en páncreas no se respetó el emparejamiento de las muestras, así que algunos intervalos pueden ser estrechos.
- Varios estudios no miden todos los pares: en fibrosis y neumonitis, {{medidos_pulmon}} de 50 en ambas listas; en el estudio mayor de páncreas, {{medidos_panc_snt}} de los SNT y {{medidos_panc_new}} de los elegidos; en GSE101794, {{medidos_ileon}} de los elegidos.
- Las firmas por enfermedad se probaron con pocos tumores por cáncer y con referencia de mama para todos. Falta repetirlo con la referencia de cada órgano.
- CPTAC y REBC comparten con TCGA el procesamiento del GDC.
- En la prueba de la actividad del hub, el control previo no se cumplió por poco, así que no se puede separar «la idea no sirve» de «esta forma de medirla no sirve». Además, el estado de mutación se asigna por paciente y no por pieza de tumor, y solo entraron los cánceres con al menos 15 tumores por grupo, lo que deja fuera a riñón y tiroides.
- La prueba entre laboratorios se cerró con {{lab_personas}} personas en dos estudios, de modo que su intervalo es ancho; GSE83687 no publica identificador de paciente y la aproximación por diagnóstico, sexo y edad puede dejar dos biopsias de la misma persona.
- Es un estudio retrospectivo. No mide detección temprana ni utilidad clínica.

## Conclusiones

Contar pares de genes desviados da una señal amplia de alteración del tejido: fuerte en muchos cánceres, parcial en otras enfermedades y débil en próstata y páncreas. No encontramos evidencia consistente de que la conexión entre hub y satélite la explique, ni con las redes revueltas, ni separando los tumores por mutación, ni leyendo al hub a través de sus satélites; y las firmas probadas no identificaron la enfermedad. Todavía no es un diagnóstico.

La lección va más allá de este puntaje. Un método basado en redes puede detectar bien por razones ajenas a su red. Antes de atribuir la detección a un mecanismo, conviene compararlo con sus propias redes revueltas y repetirlo en otra enfermedad.

## Declaraciones

**Datos y código.** Todos los datos son públicos: GDC (TCGA, CPTAC-3, REBC-THYR) y GEO, con los accesos de la Tabla 1. El código, los protocolos con su historial y los resultados por estudio se publicarán en el repositorio del proyecto, https://github.com/Inzainos/Genomic_agent, al enviar el artículo.

**Ética.** Solo se usaron datos públicos, sin identificación y de acceso abierto. No hubo contacto con pacientes.

**Uso de inteligencia artificial.** El código de análisis, la búsqueda de estudios y el borrador de este texto se hicieron con ayuda de un asistente de inteligencia artificial (Claude, de Anthropic). El autor es responsable del contenido.

**Conflictos de interés.** El autor propuso la teoría cuya aplicación se evalúa aquí. Declara no tener ningún otro conflicto de interés.

**Financiamiento.** Este trabajo no recibió financiamiento externo. Se hizo con recursos propios.

## Referencias

1. Geman D, d'Avignon C, Naiman DQ, et al. Classifying gene expression profiles from pairwise mRNA comparisons. *Stat Appl Genet Mol Biol*. 2004;3:Article19. doi:10.2202/1544-6115.1071
2. Eddy JA, Hood L, Price ND, et al. Identifying tightly regulated and variably expressed networks by Differential Rank Conservation (DIRAC). *PLoS Comput Biol*. 2010;6(5):e1000792. doi:10.1371/journal.pcbi.1000792
3. Zainos Corona E. Shadow Node Theory: Scale Invariance in the Node Satellization Algorithm [preprint]. SSRN; 2026. https://ssrn.com/abstract=6418778
4. Venet D, Dumont JE, Detours V. Most random gene expression signatures are significantly associated with breast cancer outcome. *PLoS Comput Biol*. 2011;7(10):e1002240. doi:10.1371/journal.pcbi.1002240
5. Cancer Genome Atlas Research Network, Weinstein JN, Collisson EA, et al. The Cancer Genome Atlas Pan-Cancer analysis project. *Nat Genet*. 2013;45(10):1113-1120. doi:10.1038/ng.2764
6. Grossman RL, Heath AP, Ferretti V, et al. Toward a shared vision for cancer genomic data. *N Engl J Med*. 2016;375(12):1109-1112. doi:10.1056/NEJMp1607591
7. Li Y, Dou Y, Da Veiga Leprevost F, et al. Proteogenomic data and resources for pan-cancer analysis. *Cancer Cell*. 2023;41(8):1397-1406. doi:10.1016/j.ccell.2023.06.009
8. Morton LM, Karyadi DM, Stewart C, et al. Radiation-related genomic profile of papillary thyroid carcinoma after the Chernobyl accident. *Science*. 2021;372(6543):eabg2538. doi:10.1126/science.abg2538
9. Barrett T, Wilhite SE, Ledoux P, et al. NCBI GEO: archive for functional genomics data sets—update. *Nucleic Acids Res*. 2013;41:D991-5. doi:10.1093/nar/gks1193
10. Dairo O, DePaula Oliveira L, Schaffer E, et al. FASN gene methylation is associated with fatty acid synthase expression and clinical-genomic features of prostate cancer. *Cancer Res Commun*. 2024;4(1):152-163. doi:10.1158/2767-9764.CRC-23-0248 [GSE183019]
11. Ramakrishnan S, Cortes-Gomez E, Athans SR, et al. Race-specific coregulatory and transcriptomic profiles associated with DNA methylation and androgen receptor in prostate cancer. *Genome Med*. 2024;16(1):52. doi:10.1186/s13073-024-01323-6 [GSE237995]
12. Argmann C, Hou R, Ungaro RC, et al. Biopsy and blood-based molecular biomarker of inflammation in IBD. *Gut*. 2023;72(7):1271-1287. doi:10.1136/gutjnl-2021-326451 [GSE193677]
13. Haberman Y, Karns R, Dexheimer PJ, et al. Ulcerative colitis mucosal transcriptomes reveal mitochondriopathy and personalized mechanisms underlying disease severity and treatment response. *Nat Commun*. 2019;10(1):38. doi:10.1038/s41467-018-07841-3 [GSE109142, GSE117993]
14. Lloyd-Price J, Arze C, Ananthakrishnan AN, et al. Multi-omics of the gut microbial ecosystem in inflammatory bowel diseases. *Nature*. 2019;569(7758):655-662. doi:10.1038/s41586-019-1237-9 [GSE111889]
15. Haberman Y, Schirmer M, Dexheimer PJ, et al. Age-of-diagnosis dependent ileal immune intensification and reduced alpha-defensin in older versus younger pediatric Crohn disease patients despite already established dysbiosis. *Mucosal Immunol*. 2019;12(2):491-502. doi:10.1038/s41385-018-0114-4 [GSE101794]
16. Mo A, Krishnakumar C, Arafat D, et al. African ancestry proportion influences ileal gene expression in inflammatory bowel disease. *Cell Mol Gastroenterol Hepatol*. 2020;10(1):203-205. doi:10.1016/j.jcmgh.2020.02.001 [GSE137344]
17. Li B, Tsoi LC, Swindell WR, et al. Transcriptome analysis of psoriasis in a large case-control sample: RNA-seq provides insights into disease mechanisms. *J Invest Dermatol*. 2014;134(7):1828-1838. doi:10.1038/jid.2014.28 [GSE54456]
18. Tsoi LC, Rodriguez E, Degenhardt F, et al. Atopic dermatitis is an IL-13-dominant disease with greater molecular heterogeneity compared to psoriasis. *J Invest Dermatol*. 2019;139(7):1480-1489. doi:10.1016/j.jid.2018.12.018 [GSE121212]
19. Furusawa H, Cardwell JH, Okamoto T, et al. Chronic hypersensitivity pneumonitis, an interstitial lung disease with distinct molecular signatures. *Am J Respir Crit Care Med*. 2020;202(10):1430-1444. doi:10.1164/rccm.202001-0134OC [GSE150910]
20. Flam E, Jang C, Murashige D, et al. Integrated landscape of cardiac metabolism in end-stage human nonischemic dilated cardiomyopathy. *Nat Cardiovasc Res*. 2022;1(9):817-829. doi:10.1038/s44161-022-00117-6 [GSE141910]
21. Guo Y, Walsh AM, Fearon U, et al. CD40L-dependent pathway is active at various stages of rheumatoid arthritis disease progression. *J Immunol*. 2017;198(11):4490-4501. doi:10.4049/jimmunol.1601988 [GSE89408]
22. Yang S, Tang W, Azizian A, et al. Dysregulation of HNF1B/Clusterin axis enhances disease progression in a highly aggressive subset of pancreatic cancer patients. *Carcinogenesis*. 2022;43(12):1198-1210. doi:10.1093/carcin/bgac092 [GSE183795]
23. Badea L, Herlea V, Dima SO, et al. Combined gene expression analysis of whole-tissue and microdissected pancreatic ductal adenocarcinoma identifies genes specifically overexpressed in tumor epithelia. *Hepatogastroenterology*. 2008;55(88):2016-27. PMID 19260470 [GSE15471]
24. Pei H, Li L, Fridley BL, et al. FKBP51 affects cancer cell response to chemotherapy by negatively regulating Akt. *Cancer Cell*. 2009;16(3):259-66. doi:10.1016/j.ccr.2009.07.016 [GSE16515]
25. Frankish A, Carbonell-Sala S, Diekhans M, et al. GENCODE: reference annotation for the human and mouse genomes in 2023. *Nucleic Acids Res*. 2023;51(D1):D942-D949. doi:10.1093/nar/gkac1071
26. Han H, Cho JW, Lee S, et al. TRRUST v2: an expanded reference database of human and mouse transcriptional regulatory interactions. *Nucleic Acids Res*. 2018;46(D1):D380-D386. doi:10.1093/nar/gkx1013
27. Alvarez MJ, Shen Y, Giorgi FM, et al. Functional characterization of somatic mutations in cancer using network-based inference of protein activity. *Nat Genet*. 2016;48(8):838-847. doi:10.1038/ng.3593
28. Peters LA, Perrigoue J, Mortha A, et al. A functional genomics predictive network model identifies regulators of inflammatory bowel disease. *Nat Genet*. 2017;49(10):1437-1449. doi:10.1038/ng.3947 [GSE83687]
29. Friedrich M, Pohin M, Jackson MA, et al. IL-1-driven stromal-neutrophil interactions define a subset of patients with inflammatory bowel disease that does not respond to therapies. *Nat Med*. 2021;27(11):1970-1981. doi:10.1038/s41591-021-01520-5 [GSE166925]
30. Rubin MA, Zhou M, Dhanasekaran SM, et al. alpha-Methylacyl coenzyme A racemase as a tissue biomarker for prostate cancer. *JAMA*. 2002;287(13):1662-1670. doi:10.1001/jama.287.13.1662
31. Leach ST, Yang Z, Messina I, et al. Serum and mucosal S100 proteins, calprotectin (S100A8/S100A9) and S100A12, are elevated at diagnosis in children with inflammatory bowel disease. *Scand J Gastroenterol*. 2007;42(11):1321-1331. doi:10.1080/00365520701416709
32. Leek JT, Scharpf RB, Bravo HC, et al. Tackling the widespread and critical impact of batch effects in high-throughput data. *Nat Rev Genet*. 2010;11(10):733-9. doi:10.1038/nrg2825
33. Aran D, Camarda R, Odegaard J, et al. Comprehensive analysis of normal adjacent to tumor transcriptomes. *Nat Commun*. 2017;8(1):1077. doi:10.1038/s41467-017-01027-z

## Material suplementario

{{TABLAS1}}

{{TABLAS2}}

{{TABLAS3}}
