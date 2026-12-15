---
title: "Contar pares de genes desviados separa muchos tumores del tejido sin tumor, pero la conexión entre regulador y blanco no lo explica"
subtitle: "Evaluación de la *Shadow Node Theory* en {{TOTAL}} muestras de tejido humano"
author: "Elán Zainos Corona"
date: "Borrador para revisión del autor, 15 de diciembre de 2026"
lang: es
---

## Resumen

**Antecedentes.** La *Shadow Node Theory* (SNT) propone que la enfermedad aparece cuando un gen regulador (hub) pierde el control de sus genes blanco (satélites). De ahí sale un puntaje simple: cuántos pares hub-satélite, de 50, tienen una razón de expresión fuera de lo normal. Preguntamos si ese puntaje detecta enfermedad y si la conexión entre hub y satélite es lo que lo hace funcionar.

**Métodos.** Analizamos {{TOTAL}} muestras públicas de tejido en cinco fuentes: TCGA, CPTAC-3 con REBC-THYR, y estudios de GEO de próstata, de enfermedad inflamatoria intestinal y de otras enfermedades, incluido cáncer de páncreas. Cada muestra se comparó con tejido de control de su mismo estudio, con validación cruzada. Probamos dos listas de 50 pares, una curada (SNT) y otra elegida con datos de TCGA, contra 1,000 versiones con las conexiones revueltas. Los criterios se escribieron antes de calcular cada resultado.

**Resultados.** El puntaje SNT separó tumor de tejido sin tumor en 12 tejidos de TCGA (AUC medio 0.948) y en 9 cánceres externos (0.923). Fue débil en próstata (0.655) y páncreas (0.604), y parcial en enfermedad intestinal (0.700) y en otros nueve grupos que no son cáncer (0.772, con la piel en 0.99 y los demás en 0.661). Revolver las conexiones de los pares SNT dio lo mismo en cuatro de cinco fuentes. La excepción, intestino (p = 0.003), no se repitió en los nueve grupos nuevos (p = 0.58). La lista elegida con datos superó a la curada en todas las fuentes, con una ventaja de 0.020 a 0.096. Una referencia sana de otros laboratorios no funcionó, ni siquiera con datos reprocesados por igual.

**Conclusiones.** Contar pares desviados detecta una alteración amplia de la expresión en muchos tumores, pero no demuestra pérdida de control regulatorio. El método necesita controles del mismo laboratorio, detecta poco con un corte estricto fuera de los cánceres más claros y no sirve todavía como diagnóstico.

**Palabras clave:** expresión génica; redes de regulación; cáncer; enfermedad inflamatoria intestinal; controles negativos; reproducibilidad.

## Introducción

Muchos métodos buscan enfermedad en la relación entre genes y no en cada gen por separado. Comparar dos genes de la misma muestra tiene una ventaja práctica: parte de la variación técnica se cancela. Los clasificadores por pares [1] y los análisis de rangos dentro de una red [2] usan esa idea.

La *Shadow Node Theory* (SNT) añade una hipótesis biológica. Cada hub mantiene a sus satélites en una proporción estable, y la enfermedad se ve cuando esa proporción se rompe. La hipótesis tiene dos partes que conviene separar:

1. **Detección:** los pares desviados distinguen tejido enfermo de tejido de control.
2. **Mecanismo:** lo hacen *porque* hub y satélite están conectados.

La primera puede cumplirse sin la segunda. Venet y colaboradores mostraron que la mayoría de las firmas de genes tomadas al azar también se asocian con la evolución del cáncer de mama [3]. Un tumor altera miles de genes, así que casi cualquier lista puede parecer informativa. Por eso la prueba relevante no es solo si el puntaje separa, sino si separa mejor que los mismos genes mal conectados.

Aquí evaluamos ambas partes en cinco fuentes de datos, con controles de red revuelta y criterios escritos de antemano, e informamos también lo que no funcionó.

## Métodos

### Datos

Usamos solo datos públicos y sin identificación personal (Tabla 1). De TCGA [4], a través del Genomic Data Commons (GDC) [5], tomamos los 12 proyectos con más de 30 muestras de tejido sin tumor: 644 de esas muestras, 1,200 tumores para elegir pares y otros 1,200, de pacientes distintos, para probarlos. La validación externa en cáncer usó CPTAC-3 y REBC-THYR [6]. De GEO [7] tomamos tres estudios de próstata [8, 9; GSE201284], siete de enfermedad inflamatoria intestinal [10–14; GSE165512], cinco de piel, pulmón, corazón y articulación [15–19] y tres de páncreas [20–22].

{{TABLA1}}

Cada persona aportó una sola muestra por grupo. Excluimos estudios que repetían pacientes de otro ya incluido y, en las enfermedades nuevas, los que tenían menos de 20 controles. Por eso GSE16515, con 16, se informa aparte. Dos muestras sin lecturas se descartaron.

Los conteos se convirtieron a transcritos por millón (TPM). Cuando hizo falta, la longitud de cada gen fue la unión de sus exones en GENCODE v25 [23]. En los microarreglos usamos la sonda de mayor intensidad media por gen, elegida sin ver la etiqueta. Un gen ausente de una matriz se trató como dato faltante, nunca como cero, y su par no se contó.

### Puntaje

Para cada par calculamos L = log~2~[(satélite + 0.01) / (hub + 0.01)] y lo estandarizamos con la media y la desviación estándar de los controles. Un par está desviado si |Z| > 2.5. El puntaje es el número de pares desviados, de 0 a 50. La fórmula, el umbral y la constante se fijaron antes de estos análisis y no se movieron. En mama, usar 0.1 o 1 en vez de 0.01 casi no cambió el AUC (0.990 a 0.992).

Los controles se repartieron en cinco grupos, y cada uno se puntuó con una referencia que no lo incluía. El AUC es el promedio de los cinco. En próstata, donde tumor y tejido sin tumor vienen de la misma persona, ambos quedaron en el mismo grupo.

### Listas de pares

La lista **SNT** tiene 50 pares curados antes de este estudio. La lista **elegida** sale de TRRUST v2 [24], una base de conexiones regulador-blanco tomadas de la literatura, con 7,159 pares utilizables. Tomamos los 50 pares con mayor diferencia entre tumores y controles en TCGA, con máximo cuatro satélites por hub. Al probarla dentro de TCGA, los pares se eligieron siempre sin ver el tejido evaluado ni su pariente más cercano. Para las demás fuentes se congeló una sola lista. Ambas están en la Tabla S1.

### ¿Importa la conexión?

Para la lista SNT revolvimos los satélites entre los hubs 1,000 veces: los mismos genes, con las conexiones cambiadas. Para la lista elegida revolvimos TRRUST completo y repetimos toda la selección en cada una de las 1,000 redes. El valor p, a una cola, es la proporción de redes con un AUC medio igual o mayor que el real, contando la propia red real.

### Referencia de otros laboratorios

Probamos si un banco de tejido de control de varios laboratorios puede sustituir a los controles locales. En cada tejido dejamos fuera un laboratorio y armamos la referencia con uno, dos o más de los restantes, con el mismo peso para cada uno. La varianza sumó la interna y la que hay entre laboratorios. El corte dejaba a lo más 5 % de los controles del banco por encima. Evaluamos una versión sin ajuste y otra en la que 10 controles locales corrigen la media. En intestino lo repetimos con los conteos que NCBI reprocesó con un mismo método.

### Estadística y orden del trabajo

Los intervalos de 95 % salen de 2,000 remuestreos de pacientes. Corregimos por comparaciones múltiples con el método de Holm, por separado en cada estudio; no hay una corrección para todo el artículo. El protocolo de cada estudio, con sus preguntas y criterios de lectura, se guardó en el repositorio antes de calcular sus puntajes, y los cambios se anotaron como desviaciones. No es un registro externo: los protocolos se escribieron uno tras otro, el mismo día y conociendo los resultados de los estudios anteriores. El cáncer de mama se había visto antes del primero, así que no cuenta como confirmación.

## Resultados

### El puntaje separa tumor de tejido sin tumor en la mayoría de los cánceres

En los 1,200 tumores de prueba de TCGA, el AUC medio fue 0.948 con la lista SNT y 0.969 con la elegida (Figura 1, Tabla 2). Fuera de TCGA, el puntaje separó en los 9 cánceres, con medias de 0.923 y 0.959.

![**Figura 1.** Separación entre enfermos y controles en cada grupo. La línea punteada es el azar (0.5). En TCGA, los pares elegidos nunca vieron el tejido evaluado. CPTAC incluye REBC-THYR (tiroides).](figura1.png)

{{TABLA2}}

La referencia debe ser del mismo tejido: con controles de mama, entre 91 % y 100 % del tejido sin tumor de otros órganos tuvo al menos un par desviado.

### Próstata y páncreas son puntos débiles

En 270 pacientes de próstata, la lista SNT dio un AUC medio de 0.655 (IC 95 % 0.614 a 0.696). Los datos sí contenían señal: un solo gen ya conocido, AMACR [25], dio de 0.816 a 0.916 en esos mismos estudios. En páncreas, la lista SNT dio 0.604 (0.545 a 0.661) en dos estudios de microarreglos y 0.676 en CPTAC, con RNA-seq.

### Fuera del cáncer la señal es parcial

En enfermedad inflamatoria intestinal, el AUC medio fue 0.700 (0.671 a 0.727), y 7 de 9 grupos superaron al azar. El tejido no inflamado de los mismos diagnósticos dio solo 0.633 en recto y 0.594 en íleon, así que el puntaje capta sobre todo la inflamación. Un solo gen inflamatorio, S100A8, promedió 0.830 y superó a la lista SNT en los nueve grupos.

En piel, pulmón, corazón y articulación, el AUC medio fue 0.772 (0.745 a 0.798), y los nueve grupos superaron al azar. La media engaña: psoriasis y dermatitis atópica dieron 0.99 y los otros seis grupos promediaron 0.661. Con la lista SNT, ni intestino ni estas enfermedades alcanzaron el 0.80 que fijamos para decir que el puntaje detecta la enfermedad. La lista elegida llegó a 0.823 en las segundas, también gracias a la piel: los otros seis grupos promediaron 0.736.

### Con un corte estricto se detecta menos

El AUC resume todos los cortes posibles. Con uno que deje a lo más 5 % de los controles por encima, la detección baja mucho fuera de los cánceres más claros (Tabla 3). Unos cuantos controles con muchos pares desviados bastan para subir el corte: en tiroides de TCGA, con AUC de 0.896, quedó en 14 pares y solo se detectó 4 % de los tumores. La Tabla S2 da el detalle por grupo.

{{TABLA3}}

### La conexión entre hub y satélite no explica la detección

Con la lista SNT, las conexiones reales no superaron a las revueltas en TCGA, CPTAC, próstata ni las enfermedades nuevas (Figura 2, Tabla 4). En intestino sí: 0.700 contra 0.669 (p = 0.003; Holm p = 0.009). La ventaja no dependía de un solo estudio, pero bajó de 0.031 a 0.022 al quitar el par VHL→HIF1A (p = 0.024).

Como ese resultado apareció una sola vez, lo pusimos a prueba en los nueve grupos nuevos, con el criterio escrito antes de calcular. No se repitió: 0.772 contra 0.773 (p = 0.58). Con la lista elegida, la conexión solo mostró una ventaja pequeña en CPTAC (0.008 de AUC; p = 0.021; Holm p = 0.042), que desapareció al quitar páncreas (p = 0.10).

![**Figura 2.** Ventaja de las conexiones reales sobre las revueltas. El punto es el AUC real menos la media de 1,000 redes revueltas. La barra gris llega al percentil 95 de las revueltas: solo un punto más allá de la barra supera al azar (p < 0.05, sin corregir).](figura2.png)

{{TABLA4}}

Una prueba directa tampoco apoyó el mecanismo. En TCGA, CPTAC y próstata, la correlación entre hubs y satélites SNT se perdió en el tumor *menos* que en sus versiones revueltas, lo contrario de lo que predice la teoría.

### Elegir los pares con datos mejora, aunque no por la conexión

La lista elegida superó a la SNT en todas las fuentes: +0.020 en TCGA, +0.037 en CPTAC, +0.052 en próstata, +0.034 en intestino, +0.051 en las enfermedades nuevas y +0.096 en páncreas (p ≤ 0.014 con corrección; en páncreas, p = 0.002 sin corregir, porque esa comparación no se fijó de antemano). Como las redes revueltas alcanzan casi lo mismo tras su propia selección, la mejora viene de qué genes se miden y no de cómo se conectan.

### Una referencia de otros laboratorios no basta

Con la referencia y el corte de TCGA aplicados sin ajuste en CPTAC, la lista SNT marcó de 6 % a 100 % del tejido sin tumor en los siete cánceres comparables. Un banco de varios laboratorios tampoco lo resolvió (Figura 3). En recto y colon, al pasar de uno a cuatro laboratorios de referencia, los controles marcados por error bajaron de 75.2 % a 20.5 %, pero los enfermos detectados también bajaron, de 74.5 % a 20.5 %. El banco se volvió más tolerante, no más preciso. Corregir la media con 10 controles locales redujo los errores sin recuperar la detección.

![**Figura 3.** Banco de controles en recto y colon, lista SNT. Si el banco sirviera, la línea de enfermos quedaría muy por encima de la de controles al agregar laboratorios.](figura3.png)

Los datos reprocesados por NCBI con un mismo método tampoco ayudaron. En las mismas muestras y sin ajuste, los controles marcados subieron de 26 % a 38 % en recto y colon; en íleon bajaron de 44 % a 33 %, pero la detección cayó de 56 % a 34 %. Esto sugiere que la diferencia entre laboratorios nace antes del cálculo: en la toma de muestra, los pacientes o la secuenciación.

## Discusión

Los datos apoyan la primera parte de la hipótesis y no la segunda. Contar pares desviados separa muchos tumores del tejido sin tumor, dentro y fuera de TCGA. Pero los mismos genes con las conexiones revueltas lo hacen igual de bien en casi todas las pruebas. Lo más sencillo es pensar que el puntaje mide una alteración amplia de la expresión, en línea con lo descrito para firmas al azar [3]. Eso podría explicar también por qué rinde menos en próstata, en páncreas y en varias enfermedades que no son cáncer, aunque aquí no medimos cuánto cambia cada tejido.

El resultado de intestino muestra por qué conviene repetir. Aislado, con p = 0.003 y corrección por comparaciones múltiples, parecía apoyar la teoría. La prueba siguiente, con el criterio ya escrito, no lo confirmó.

Esto no descarta toda forma de la SNT. Medimos RNA en tejido completo, que mezcla tipos de célula y no mide la actividad de la proteína reguladora. La regulación también depende del tejido, y TRRUST no lo distingue. Datos de proteína, de célula única o de perturbación de hubs serían una prueba más directa. Lo que sí se puede decir es que la detección por sí sola no es evidencia del mecanismo.

En la práctica, el puntaje exige controles del mismo tejido y del mismo laboratorio, lo que coincide con lo que se sabe de los efectos de lote [26]. Además, en varios grupos un solo gen conocido funcionó mejor. La comparación no es pareja, porque esos genes son propios de cada enfermedad y los pares pretenden ser generales, pero indica cuánta señal dejó sin captar.

### Limitaciones

- El tejido sin tumor suele ser vecino al tumor y no equivale a tejido de una persona sana [27]. En enfermedades que no son cáncer, los controles a veces vienen de donantes o de cirugías distintas.
- No ajustamos por pureza del tumor, composición celular, edad ni lote. Detectar una biopsia inflamada puede reflejar qué células contiene.
- Los protocolos no se registraron fuera del repositorio y cada uno se escribió conociendo los anteriores.
- Algunos grupos comparten controles o personas, así que los intervalos de las medias pueden ser algo estrechos.
- Varios estudios no miden todos los pares: en fibrosis y neumonitis, 44 de 50 en ambas listas; en el estudio mayor de páncreas, 37 de los SNT y 42 de los elegidos; en GSE101794, 41 de los elegidos.
- CPTAC y REBC comparten con TCGA el procesamiento del GDC.
- Es un estudio retrospectivo. No mide detección temprana ni utilidad clínica.

## Conclusiones

El número de pares de genes desviados separa muchos tumores del tejido sin tumor y capta parte de la señal de otras enfermedades. No encontramos evidencia consistente de que la conexión entre hub y satélite sea la causa. Las propuestas basadas en redes deberían compararse con sus propias redes revueltas, y repetirse en otra enfermedad, antes de atribuir la detección a un mecanismo.

## Declaraciones

**Datos y código.** Todos los datos son públicos: GDC (TCGA, CPTAC-3, REBC-THYR) y GEO, con los accesos de la Tabla 1. El código, los protocolos con su historial y los resultados por estudio están en el repositorio del proyecto, https://github.com/Inzainos/Genomic_agent.

**Ética.** Solo se usaron datos públicos, sin identificación y de acceso abierto. No hubo contacto con pacientes.

**Uso de inteligencia artificial.** El código de análisis, la búsqueda de estudios y el borrador de este texto se hicieron con ayuda de un asistente de inteligencia artificial (Claude, de Anthropic). El autor es responsable del contenido.

**Financiamiento, conflictos de interés y afiliación.** [Por declarar por el autor.]

## Referencias

1. Geman D, d'Avignon C, Naiman DQ, et al. Classifying gene expression profiles from pairwise mRNA comparisons. *Stat Appl Genet Mol Biol*. 2004;3:Article19. doi:10.2202/1544-6115.1071
2. Eddy JA, Hood L, Price ND, et al. Identifying tightly regulated and variably expressed networks by Differential Rank Conservation (DIRAC). *PLoS Comput Biol*. 2010;6(5):e1000792. doi:10.1371/journal.pcbi.1000792
3. Venet D, Dumont JE, Detours V. Most random gene expression signatures are significantly associated with breast cancer outcome. *PLoS Comput Biol*. 2011;7(10):e1002240. doi:10.1371/journal.pcbi.1002240
4. Cancer Genome Atlas Research Network, Weinstein JN, Collisson EA, et al. The Cancer Genome Atlas Pan-Cancer analysis project. *Nat Genet*. 2013;45(10):1113-20. doi:10.1038/ng.2764
5. Grossman RL, Heath AP, Ferretti V, et al. Toward a shared vision for cancer genomic data. *N Engl J Med*. 2016;375(12):1109-12. doi:10.1056/NEJMp1607591
6. Morton LM, Karyadi DM, Stewart C, et al. Radiation-related genomic profile of papillary thyroid carcinoma after the Chernobyl accident. *Science*. 2021;372(6543). doi:10.1126/science.abg2538
7. Barrett T, Wilhite SE, Ledoux P, et al. NCBI GEO: archive for functional genomics data sets—update. *Nucleic Acids Res*. 2013;41:D991-5. doi:10.1093/nar/gks1193
8. Dairo O, DePaula Oliveira L, Schaffer E, et al. FASN gene methylation is associated with fatty acid synthase expression and clinical-genomic features of prostate cancer. *Cancer Res Commun*. 2024;4(1):152-163. doi:10.1158/2767-9764.CRC-23-0248 [GSE183019]
9. Ramakrishnan S, Cortes-Gomez E, Athans SR, et al. Race-specific coregulatory and transcriptomic profiles associated with DNA methylation and androgen receptor in prostate cancer. *Genome Med*. 2024;16(1):52. doi:10.1186/s13073-024-01323-6 [GSE237995]
10. Argmann C, Hou R, Ungaro RC, et al. Biopsy and blood-based molecular biomarker of inflammation in IBD. *Gut*. 2023;72(7):1271-1287. doi:10.1136/gutjnl-2021-326451 [GSE193677]
11. Haberman Y, Karns R, Dexheimer PJ, et al. Ulcerative colitis mucosal transcriptomes reveal mitochondriopathy and personalized mechanisms underlying disease severity and treatment response. *Nat Commun*. 2019;10(1):38. doi:10.1038/s41467-018-07841-3 [GSE109142, GSE117993]
12. Lloyd-Price J, Arze C, Ananthakrishnan AN, et al. Multi-omics of the gut microbial ecosystem in inflammatory bowel diseases. *Nature*. 2019;569(7758):655-662. doi:10.1038/s41586-019-1237-9 [GSE111889]
13. Haberman Y, Schirmer M, Dexheimer PJ, et al. Age-of-diagnosis dependent ileal immune intensification and reduced alpha-defensin in older versus younger pediatric Crohn disease patients despite already established dysbiosis. *Mucosal Immunol*. 2019;12(2):491-502. doi:10.1038/s41385-018-0114-4 [GSE101794]
14. Mo A, Krishnakumar C, Arafat D, et al. African ancestry proportion influences ileal gene expression in inflammatory bowel disease. *Cell Mol Gastroenterol Hepatol*. 2020;10(1):203-205. doi:10.1016/j.jcmgh.2020.02.001 [GSE137344]
15. Li B, Tsoi LC, Swindell WR, et al. Transcriptome analysis of psoriasis in a large case-control sample: RNA-seq provides insights into disease mechanisms. *J Invest Dermatol*. 2014;134(7):1828-1838. doi:10.1038/jid.2014.28 [GSE54456]
16. Tsoi LC, Rodriguez E, Degenhardt F, et al. Atopic dermatitis is an IL-13-dominant disease with greater molecular heterogeneity compared to psoriasis. *J Invest Dermatol*. 2019;139(7):1480-1489. doi:10.1016/j.jid.2018.12.018 [GSE121212]
17. Furusawa H, Cardwell JH, Okamoto T, et al. Chronic hypersensitivity pneumonitis, an interstitial lung disease with distinct molecular signatures. *Am J Respir Crit Care Med*. 2020;202(10):1430-1444. doi:10.1164/rccm.202001-0134OC [GSE150910]
18. Flam E, Jang C, Murashige D, et al. Integrated landscape of cardiac metabolism in end-stage human nonischemic dilated cardiomyopathy. *Nat Cardiovasc Res*. 2022;1(9):817-829. doi:10.1038/s44161-022-00117-6 [GSE141910]
19. Guo Y, Walsh AM, Fearon U, et al. CD40L-dependent pathway is active at various stages of rheumatoid arthritis disease progression. *J Immunol*. 2017;198(11):4490-4501. doi:10.4049/jimmunol.1601988 [GSE89408]
20. Yang S, Tang W, Azizian A, et al. Dysregulation of HNF1B/Clusterin axis enhances disease progression in a highly aggressive subset of pancreatic cancer patients. *Carcinogenesis*. 2022;43(12):1198-1210. doi:10.1093/carcin/bgac092 [GSE183795]
21. Badea L, Herlea V, Dima SO, et al. Combined gene expression analysis of whole-tissue and microdissected pancreatic ductal adenocarcinoma identifies genes specifically overexpressed in tumor epithelia. *Hepatogastroenterology*. 2008;55(88):2016-27. PMID 19260470 [GSE15471]
22. Pei H, Li L, Fridley BL, et al. FKBP51 affects cancer cell response to chemotherapy by negatively regulating Akt. *Cancer Cell*. 2009;16(3):259-66. doi:10.1016/j.ccr.2009.07.016 [GSE16515]
23. Frankish A, Carbonell-Sala S, Diekhans M, et al. GENCODE: reference annotation for the human and mouse genomes in 2023. *Nucleic Acids Res*. 2023;51(D1):D942-D949. doi:10.1093/nar/gkac1071
24. Han H, Cho JW, Lee S, et al. TRRUST v2: an expanded reference database of human and mouse transcriptional regulatory interactions. *Nucleic Acids Res*. 2018;46(D1):D380-D386. doi:10.1093/nar/gkx1013
25. Alinezhad S, Väänänen RM, Ochoa NT, et al. Global expression of AMACR transcripts predicts risk for prostate cancer. *BMC Urol*. 2016;16:10. doi:10.1186/s12894-016-0128-8
26. Leek JT, Scharpf RB, Bravo HC, et al. Tackling the widespread and critical impact of batch effects in high-throughput data. *Nat Rev Genet*. 2010;11(10):733-9. doi:10.1038/nrg2825
27. Aran D, Camarda R, Odegaard J, et al. Comprehensive analysis of normal adjacent to tumor transcriptomes. *Nat Commun*. 2017;8(1):1077. doi:10.1038/s41467-017-01027-z

## Material suplementario

{{TABLAS1}}

{{TABLAS2}}
