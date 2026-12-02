# Hoja de ejercicios 3 · BLAST con Biopython

**Asignatura:** T04 · Bioinformática en laboratorio
**Sesión de referencia:** Sesión 04 — *Biopython. Usando BLAST*
**Fecha:** noviembre de 2026

---

## 1. Introducción

Esta hoja de ejercicios gira en torno a una misma pregunta, planteada de cuatro
formas distintas: *tengo una secuencia y no sé qué es; ¿con qué se parece de
todo lo que ya conocemos?* Es exactamente el problema que resuelve BLAST
(*Basic Local Alignment Search Tool*), y en cada ejercicio cambia el tipo de
secuencia de partida, la base de datos y, por tanto, el programa de la familia
BLAST que hay que elegir:

| Ejercicio | Consulta | Base de datos | Programa | Por qué |
|---|---|---|---|---|
| 1. Alerta epidemiológica | ADN (16S) | ADN (16S rRNA) | `blastn` | nucleótido contra nucleótido |
| 2. Caza de enzimas | ADN de función desconocida | Proteínas (Swiss-Prot) | `blastx` | no sabemos el marco de lectura: se traduce en los 6 |
| 3. Proteínas célebres | Proteínas | ADN (genoma humano) | `tblastn` | proteína contra un genoma traducido en 6 marcos |
| 4. Árbol de la vida | Proteína | Proteínas (nr) | `blastp` | proteína contra proteína |

Elegir bien el programa no es un detalle: si en el ejercicio 2 hubiéramos usado
`blastn`, estaríamos buscando parecido a nivel de ADN, que se pierde mucho antes
que el parecido a nivel de proteína por la degeneración del código genético.

## 2. Metodología común

Todo el código está en la carpeta `scripts/` y sigue el esquema visto en clase:

1. **Lanzar la búsqueda.** En modo online se envía la consulta a los servidores
   del NCBI y en modo local se invoca el ejecutable de BLAST+ con
   `subprocess.run(..., "-outfmt", "5")` para obtener XML.
2. **Guardar el XML en disco** nada más recibirlo, para no depender de nuevo de
   la red al analizarlo.
3. **Procesar el resultado con `Bio.SearchIO`** (la jerarquía
   *resultado → hit → HSP*) y calcular las métricas de la diapositiva 47:

   - **Identidad** = coincidencias / longitud del alineamiento local (HSP).
   - **Cobertura de la consulta** = tramo de la consulta alineado / longitud de la consulta.
   - **Cobertura del *subject*** = tramo alineado / longitud de la secuencia encontrada.
   - **E-value** y **bitscore**, que son los que de verdad indican si el
     parecido es significativo o puede deberse al azar.

Las funciones comunes están en `scripts/utilidades.py`.

### Una incidencia práctica que conviene contar

Al lanzar las búsquedas online con `NCBIWWW.qblast()` nos topamos con una de las
desventajas de BLAST remoto que señala la teoría (diapositiva 17): **dependemos
de la disponibilidad de los servidores del NCBI**. Incluso la consulta más
pequeña (56 nucleótidos contra la base 16S) pasó horas en cola con estado
`WAITING`, y como `qblast()` mantiene la conexión abierta mientras espera, un
corte de red o la suspensión del portátil hacía que se perdiera la búsqueda.

La solución fue separar las tres fases que `qblast()` hace por dentro, usando la
API URL del NCBI: **enviar** (`CMD=Put`, que devuelve un identificador *RID*),
**consultar el estado** (`FORMAT_OBJECT=SearchInfo`) y **descargar**
(`CMD=Get&FORMAT_TYPE=XML`). El RID se guarda en un fichero `.rid`, de modo que
si algo se interrumpe el script retoma la misma búsqueda en lugar de volver a
la cola. Es un buen ejemplo práctico de por qué en un laboratorio con mucho
volumen de consultas compensa tener BLAST en local.

---

## 3. Ejercicio 1 · Alerta epidemiológica

### Planteamiento

Un niño llega a urgencias con rigidez de nuca, fiebre muy alta y petequias.
Esa tríada apunta a meningitis bacteriana y, en concreto, las petequias hacen
pensar en el meningococo. Del líquido cefalorraquídeo se amplifica por PCR un
fragmento del gen del ARN ribosomal 16S, que es el "código de barras" clásico
para identificar bacterias: tiene zonas muy conservadas (donde se anclan los
cebadores universales) y zonas variables que distinguen géneros y especies.

Secuencia recibida (56 nt):

```
GACGGCAGCACAGAGAAGCTTGCTTCTCGGGTGGCGAGTGGCGAACGGGTGAGTAA
```

### Cómo se ha resuelto

- **Programa:** `blastn` clásico (sin megablast), más sensible para una consulta
  tan corta.
- **Base de datos:** `16S_ribosomal_RNA`, la colección de secuencias 16S de
  **cepas tipo** del NCBI (27 657 secuencias). Es la más adecuada para
  identificar una especie: es pequeña, está curada y cada especie está
  representada por su cepa de referencia.
- **Online:** `rRNA_typestrains/16S_ribosomal_RNA` en el NCBI.
- **Local:** la misma base descargada de `ftp.ncbi.nlm.nih.gov/blast/db/` y
  ejecutada con BLAST+ 2.17.0
  (`python ejercicio1_alerta_epidemiologica.py --local`).

### Resultados

Las búsquedas online y local devolvieron **exactamente los mismos diez
resultados, con idénticos E-values y bitscores**, lo cual es de esperar
porque la base de datos es la misma. La diferencia estuvo en el tiempo de
espera: varias horas en la cola del NCBI frente a menos de un segundo en
local.

| # | Especie | Identidad | Cobertura consulta | Bitscore | E-value |
|---|---|---|---|---|---|
| 1 | ***Neisseria meningitidis*** M1027 | **56/56 (100 %)** | 100 % | **102,3** | **2,1·10⁻²²** |
| 2 | *Neisseria gonorrhoeae* NCTC 8375 | 55/56 (98,2 %) | 100 % | 97,8 | 9,0·10⁻²¹ |
| 3 | *Neisseria sicca* ATCC 29256 | 55/56 (98,2 %) | 100 % | 97,8 | 9,0·10⁻²¹ |
| 4 | *Neisseria cinerea* ATCC 14685 | 55/56 (98,2 %) | 100 % | 97,8 | 9,0·10⁻²¹ |
| 5 | *Neisseria mucosa* DSM 17611 | 55/56 (98,2 %) | 100 % | 97,8 | 9,0·10⁻²¹ |
| 6–10 | *N. macacae, N. mucosa, N. perflava, N. weaveri, N. dumasiana* | 55/56 (98,2 %) | 100 % | 97,8 | 9,0·10⁻²¹ |

### Interpretación

**Sí, estamos ante una emergencia vital.** La secuencia coincide al 100 %, sin
huecos y en toda su longitud, con el 16S de *Neisseria meningitidis*, el
meningococo. Es además el único resultado con esa puntuación: todas las demás
especies del género tienen al menos un nucleótido distinto. Por ejemplo,
*N. gonorrhoeae* lleva una G donde el paciente tiene una A (posición 14 del
fragmento):

```
Paciente        GACGGCAGCACAGAGAAGCTTGCTTCTCGGGTGGCGAGTGGCGAACGGGTGAGTAA
                ||||||||||||| ||||||||||||||||||||||||||||||||||||||||||
N. gonorrhoeae  GACGGCAGCACAGGGAAGCTTGCTTCTCGGGTGGCGAGTGGCGAACGGGTGAGTAA
```

Dos lecturas complementarias de estos números:

- **Todos los resultados son significativos** (E-value del orden de 10⁻²¹):
  ninguno se debe al azar, porque todos pertenecen al mismo género. Lo que
  distingue la especie no es el E-value, sino la diferencia de un nucleótido.
- **Cobertura del *subject* baja (≈4 %).** Es lo esperable: el fragmento
  amplificado mide 56 nt y el gen 16S completo unos 1 500. La cobertura que
  importa aquí es la de la consulta, que es del 100 %.

También conviene ser prudentes. Con 56 nucleótidos, la diferencia entre el
primer y el segundo puesto es de una sola base, de modo que un error de
secuenciación en esa posición podría cambiar el resultado. En la práctica
clínica se confirmaría con un fragmento más largo del 16S o con una PCR
específica de meningococo (por ejemplo, del gen *ctrA*). Aun así, el cuadro
clínico (petequias incluidas) y el resultado molecular apuntan en la misma
dirección. Lo indicado es iniciar antibioterapia de inmediato, aislar al
paciente y avisar a Salud Pública para la quimioprofilaxis de los contactos
cercanos, porque la enfermedad meningocócica invasiva es de declaración
obligatoria urgente.

---

## 4. Ejercicio 2 · La caza de enzimas industriales

### Planteamiento

Desde los géiseres de Yellowstone nos llega ADN crudo de una bacteria. Buscamos
enzimas que resistan el calor, pero no sabemos qué gen tenemos delante, en qué
hebra está ni en qué marco de lectura se lee:

```
CTCTCCTGGGACCTGGCCAAGGTGCGCACCGACCTGCCCCTGGAGGTGGACTTCGCCAAAAGGCGGGAGC
```

### ¿Qué significa no conocer la dirección ni el marco de lectura?

El código genético se lee de tres en tres, y el ADN tiene dos hebras. Por tanto,
cualquier fragmento admite **seis traducciones posibles**: tres marcos en la
hebra directa (+1, +2, +3) y otros tres en la complementaria inversa (−1, −2,
−3). Solo una de ellas, como mucho, es la proteína real.

El primer paso fue traducir los seis marcos con Biopython, buscando codones de
parada que permitieran descartar alguno:

| Marco | Traducción | Paradas |
|---|---|---|
| +1 | `LSWDLAKVRTDLPLEVDFAKRRE` | 0 |
| +2 | `SPGTWPRCAPTCPWRWTSPKGGS` | 0 |
| +3 | `LLGPGQGAHRPAPGGGLRQKAG` | 0 |
| −1 | `APAFWRSPPPGAGRCAPWPGPRR` | 0 |
| −2 | `LPPFGEVHLQGQVGAHLGQVPGE` | 0 |
| −3 | `SRLLAKSTSRGRSVRTLARSQE` | 0 |

Ninguno tiene codones de parada, así que a ojo no hay forma de decidir. Esto
tiene una explicación biológica. La secuencia tiene un **68,6 % de GC**, un
valor típico de *Thermus* y otros termófilos: el par G-C forma tres puentes de
hidrógeno y estabiliza el ADN a altas temperaturas. Los codones de parada
(TAA, TAG, TGA) son ricos en A y T, de modo que en un genoma tan rico en GC
aparecen muy poco por azar, incluso en los marcos que no codifican nada.

Precisamente para esta situación existe **`blastx`**: traduce la consulta en los
seis marcos y compara cada traducción contra una base de datos de proteínas.
Como base se eligió **Swiss-Prot**, porque sus entradas están revisadas a mano
y traen nombres de proteína fiables, que es justo lo que pide el enunciado.

### Resultados (BLAST+ 2.17.0 en local, contra Swiss-Prot)

| # | Proteína | Organismo | Identidad | E-value |
|---|---|---|---|---|
| 1 | **DNA polymerase I, thermostable (Taq polymerase 1)** | ***Thermus aquaticus*** | **23/23 (100 %)** | **2,6·10⁻⁸** |
| 2 | DNA polymerase I, thermostable (TAC polymerase 1) | *Thermus caldophilus* | 16/23 (69,6 %) | 2,6·10⁻³ |
| 3 | DNA polymerase I, thermostable (Tth polymerase 1) | *Thermus thermophilus* HB8 | 16/23 (69,6 %) | 2,7·10⁻³ |
| 4 | DNA polymerase I, thermostable (TFI polymerase 1) | *Thermus filiformis* | 16/22 (72,7 %) | 3,6·10⁻³ |
| 5 | DNA polymerase I, thermostable (Tfl polymerase 1) | *Thermus thermophilus* | 15/22 (68,2 %) | 7,6·10⁻³ |
| 6 | DNA polymerase I | *Deinococcus radiodurans* | 11/22 (50,0 %) | 2,2 |
| 7–10 | Proteínas sin relación (transportador de colina, GCP-3, Pol θ, FEN-1) | varios | — | 2,5 – 6,4 |

```
Consulta (marco +1)  LSWDLAKVRTDLPLEVDFAKRRE
                     LSWDLAKVRTDLPLEVDFAKRRE
Taq (aa 241-263)     LSWDLAKVRTDLPLEVDFAKRRE
```

### Interpretación

**La proteína descubierta es la ADN polimerasa I termoestable de *Thermus
aquaticus*, es decir, la Taq polimerasa** (Swiss-Prot P19821). Las 23
posiciones coinciden, el marco correcto es el **+1** y el fragmento corresponde
a los aminoácidos 241-263 de una proteína de 832.

El hallazgo tiene gracia histórica. *Thermus aquaticus* se aisló precisamente en
las fuentes termales de Yellowstone, y su polimerasa es la enzima que hizo
posible la PCR moderna, porque aguanta los ciclos a 95 °C sin desnaturalizarse.
Es justo la enzima termorresistente que buscaba la empresa.

Algunos matices al leer la tabla:

- **El E-value (2,6·10⁻⁸) parece "modesto" comparado con otros ejercicios.** No
  es que el parecido sea dudoso: la consulta solo tiene 23 aminoácidos, y con
  tan pocas posiciones el bitscore máximo alcanzable es bajo. Lo informativo es
  que la identidad es del 100 % y que el siguiente resultado cae cinco órdenes
  de magnitud.
- **Los puestos 2 a 5 son las polimerasas homólogas de otras especies de
  *Thermus*** (Tth, Tfl, TFI...), con alrededor de un 70 % de identidad. Todas
  son enzimas termoestables de uso comercial, lo que confirma que estamos en la
  familia correcta.
- **A partir del puesto 6 el E-value supera 1**, es decir, se esperan más
  coincidencias así por puro azar. Esos resultados (un transportador de
  colina, una proteína del centrosoma de ratón...) son ruido y no deben
  interpretarse.
- **La cobertura del *subject* es del 2,8 %**, lo esperable para un fragmento
  de 70 nt de un gen de unos 2 500 nt.

---

## 5. Ejercicio 3 · Proteínas célebres contra el genoma humano

### Planteamiento y elección de proteínas

De la tabla de proteínas célebres se eligieron tres con funciones muy distintas
y con estructuras génicas que dan juego al buscarlas en el genoma:

| Proteína | UniProt | Gen | Función | Longitud |
|---|---|---|---|---|
| **Mioglobina** | P02144 | *MB* | Almacena oxígeno en el músculo; prima de la hemoglobina | 154 aa |
| **Albúmina** | P02768 | *ALB* | Proteína más abundante del plasma; mantiene la presión oncótica y transporta hormonas, fármacos y ácidos grasos | 609 aa |
| **Oxitocina** | P01178 | *OXT* | Hormona del parto, la lactancia y el vínculo social. Se sintetiza como un precursor (oxitocina + neurofisina 1) | 125 aa |

Los tres FASTA se descargaron de UniProt y se unieron en un único fichero
(`datos/ej3_tres_proteinas.fasta`).

### Cómo se ha resuelto

- **Programa: `tblastn`.** La consulta es proteína y la base de datos es un
  genoma (ADN), así que hay que traducir el genoma en sus seis marcos para
  poder comparar.
- **Base de datos local:** el ensamblaje de referencia humano **GRCh38.p14**
  descargado del NCBI (973 MB comprimido, 705 secuencias entre cromosomas,
  ADN mitocondrial, loci alternativos y parches) y formateado con:

  ```
  makeblastdb -in GCF_000001405.40_GRCh38.p14_genomic.fna -dbtype nucl -out GRCh38 -parse_seqids
  ```

- **Una sola ejecución de BLAST**, que es lo que el enunciado valora. La clave
  es que BLAST acepta un **FASTA con varias secuencias** y trata cada registro
  como una consulta independiente. Así se lanza `tblastn` una única vez y
  devuelve un único XML con tres resultados, que se recorre con
  `SearchIO.parse()` (en lugar de `read()`, que solo admite uno):

  ```python
  blast_local("tblastn", "datos/genoma_humano/GRCh38",
              "datos/ej3_tres_proteinas.fasta", ..., extra=["-evalue", "1e-5"])
  for resultado in SearchIO.parse(xml, "blast-xml"):
      ...
  ```

  La búsqueda completa contra los 3 100 millones de bases del genoma tardó
  **32 segundos** con 8 hilos.

### Lo que hay que saber para leer el resultado

En un genoma eucariota los genes están **partidos en exones** separados por
intrones. BLAST no sabe nada de *splicing*, así que no devuelve "el gen" como
un único alineamiento, sino **un HSP por cada exón** (o trozo de exón). Leer
el resultado consiste en reconstruir el gen a partir de esas piezas.

Al hacerlo aparecen además HSP en **genes vecinos parecidos**: parálogos que
se originaron por duplicación del gen ancestral y que siguen en la misma
región cromosómica. Para separarlos, el script aplica dos criterios
biológicos: los exones de un mismo gen están en la **misma hebra** y **juntos**
(a menos de 5 kb de los HSP de alta identidad).

### Resultados

| Proteína | Cromosoma | Posición (GRCh38) | Hebra | HSP del gen | Cobertura | Mejor E-value | Otros genes detectados |
|---|---|---|---|---|---|---|---|
| Mioglobina | **22** | 35 607 300 – 35 617 257 (10,0 kb) | − | 3 | 100 % | 7,1·10⁻⁴¹ | — |
| Albúmina | **4** | 73 404 328 – 73 419 639 (15,3 kb) | + | 12 | 95,2 % | 5,6·10⁻³⁷ | 5 HSP (34-56 % id.) entre 73,44 y 73,50 Mb |
| Oxitocina | **20** | 3 071 656 – 3 072 415 (0,8 kb) | + | 2 | 100 % | 4,9·10⁻⁴³ | 1 HSP (89,6 % id.) en la hebra − a 3,08 Mb |

### Interpretación

**Mioglobina (cromosoma 22).** Es el caso más limpio: tres HSP en la hebra
negativa que cubren la proteína al 100 %, lo que corresponde a los **tres
exones codificantes** típicos de la familia de las globinas (NCBI Gene
anota más exones para *MB*, pero los adicionales son exones no traducidos de
transcritos alternativos). Como el gen está en la hebra
negativa, el primer exón (aminoácidos 1-32) es el de mayor coordenada y el
último el de menor coordenada. Que cada exón aparezca en un marco distinto
(−1, −2, −3) es lo normal: los intrones no tienen por qué medir un múltiplo
de tres.

**Albúmina (cromosoma 4).** Doce HSP en unos 15 kb, cada uno con un tramo
consecutivo de la proteína, que reconstruyen un gen con muchos exones
pequeños (NCBI Gene anota 15 exones en *ALB*; los que faltan son los más
cortos o los que contienen mucha región no traducida). Lo más interesante son
los **cinco HSP adicionales**, con un 34-56 % de identidad, en la misma hebra y
justo a continuación del gen. Al cruzar sus coordenadas con NCBI Gene, tres
caen dentro de la **alfafetoproteína** (*AFP*, 73 436 220 – 73 456 173), la
"albúmina fetal", y dos dentro de la **afamina** (*AFM*, 73 481 744 –
73 504 000). Son genes de la **familia de la albúmina**, dispuestos en tándem
en 4q13. Con una sola búsqueda se ve la huella de duplicaciones génicas
antiguas.

**Oxitocina (cromosoma 20).** Dos HSP en la hebra positiva cubren el
precursor completo. El resultado más llamativo es el tercer HSP, que cae
**a solo 10 kb, en la hebra contraria**, con un 89,6 % de identidad y
alineado justo con la región de la **neurofisina** (aminoácidos 40-106). Sus
coordenadas caen dentro del gen de la **vasopresina** (*AVP*, 3 082 556 –
3 084 724, hebra −, según NCBI Gene), la hormona antidiurética. Oxitocina y
vasopresina proceden de la duplicación de un gen ancestral y siguen juntas en
el cromosoma 20, orientadas "cola con cola". La parte hormonal (los nueve
primeros aminoácidos) es distinta en cada una, pero la neurofisina que las
acompaña se ha conservado mucho mejor.

**Una observación sobre la identidad.** Una proteína humana buscada en el
genoma humano debería dar un 100 % de identidad, y algunos HSP del gen propio
se quedan en el 74-88 %. No es un error: cuando el alineamiento local llega
al borde de un exón, BLAST sigue extendiéndolo unos cuantos aminoácidos más
por el intrón, donde ya no hay parecido, y eso baja el porcentaje. Las
coordenadas de los HSP son, por tanto, aproximadas en los extremos. Para
definir exones con precisión se usarían herramientas que sí modelan el
*splicing*, como Exonerate o Spaln.

---

## 6. Ejercicio 4 · El árbol de la vida

### Planteamiento

Queremos estudiar cómo ha evolucionado el transporte de oxígeno en los
vertebrados partiendo de la **hemoglobina alfa humana** (UniProt P69905, gen
*HBA1*, 142 aminoácidos):

```
MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSHGSAQVKGHGKKVADALTNAVAHV
DDMPNALSALSDLHAHKLRVDPVNFKLLSHCLLVTLAAHLPAEFTPAVHASLDKFLASVSTVLTSKYR
```

### Cómo se ha resuelto

Lo que pide el enunciado es `blastp` contra **nr** (*non-redundant*, la
mayor colección de proteínas del NCBI), imprimiendo los 10 mejores
resultados.

nr no se puede descargar a un equipo personal (ocupa cientos de GB), así que
esta búsqueda tiene que ser online. Fue la parte más difícil de completar: las
peticiones enviadas desde el script por la API del NCBI pasaron horas en cola
y, en tres ocasiones, el identificador de la búsqueda (RID) caducó antes de
poder recoger el resultado. Finalmente se lanzó desde el formulario web de
BLAST con los mismos parámetros (blastp, nr, 10 resultados) y el XML se
descargó a partir de su RID (`H05PUBK1014`). El script lo lee de
`resultados/` igual que si lo hubiera obtenido él mismo.

Se intentó además filtrar nr por taxonomía (excluyendo *Homo sapiens* y, en
otra búsqueda, a todos los mamíferos), pero el NCBI canceló ambas con el
mensaje *CPU usage limit was exceeded*: filtrar por organismo una base del
tamaño de nr supera el tiempo de cálculo que el servicio público concede a
cada búsqueda.

Como se verá, el top 10 de nr está copado por la propia hemoglobina humana.
Por eso, como complemento, el mismo `blastp` se ejecutó en local contra
**Swiss-Prot**. Al ser una base revisada a mano, con una entrada por proteína
y especie, muestra la diversidad de especies sin redundancia. Pidiendo
suficientes resultados (hasta 1 000, con E < 10⁻⁵) llega además hasta los
parientes más lejanos de la hemoglobina dentro de nuestro propio genoma.

### Resultados en nr (online): los 10 mejores

| # | Entrada | Descripción | Especie | Identidad | Diferencia | E-value |
|---|---|---|---|---|---|---|
| 1 | AAX29522.1 | Hemoglobina α2 (construcción sintética) | — | 142/142 (100 %) | — | 3,3·10⁻⁹⁷ |
| 2 | NP_000508.1 | Hemoglobina subunidad α (RefSeq) | *Homo sapiens* | 142/142 (100 %) | — | 4,9·10⁻⁹⁷ |
| 3 | 3IA3, cadena B | Estructura cristalográfica (PDB) | *Homo sapiens* | 142/142 (100 %) | — | 5,9·10⁻⁹⁷ |
| 4 | AKZ66543.1 | Cadena α2 mutante | *Homo sapiens* | 141/142 (99,3 %) | L92I | 8,1·10⁻⁹⁷ |
| 5 | AXY55002.1 | Subunidad α2 mutante | *Homo sapiens* | 141/142 (99,3 %) | K128R | 9,8·10⁻⁹⁷ |
| 6 | AAN04486.1 | Hemoglobina α2 | *Homo sapiens* | 141/142 (99,3 %) | V63M | 1,4·10⁻⁹⁶ |
| 7 | AAF72612.1 | Globina α2 | *Homo sapiens* | 141/142 (99,3 %) | R32K | 2,0·10⁻⁹⁶ |
| 8 | SAI82135.1 | Globina C1 (anotación TPA) | *Homo sapiens* | 142/142 (100 %) | — | 2,1·10⁻⁹⁶ |
| 9 | XP_030858703.1 | Hemoglobina subunidad α | *Gorilla gorilla gorilla* | 141/142 (99,3 %) | E24D | 2,5·10⁻⁹⁶ |
| 10 | ABF56145.1 | Híbrido α1-α2 | *Homo sapiens* | 141/142 (99,3 %) | N69K | 3,9·10⁻⁹⁶ |

*La columna "Diferencia" indica el único cambio respecto a la consulta
(aminoácido humano, posición, aminoácido de la entrada). Cobertura de la
consulta: 100 % en los diez casos. Búsqueda del 02/12/2026.*

**Qué nos dice este top 10.** Nueve de los diez resultados son la propia
hemoglobina α humana registrada de distintas maneras: la secuencia de
referencia de RefSeq, una estructura de rayos X, una construcción sintética
para expresarla en el laboratorio y varias variantes de un solo aminoácido
descritas en pacientes o en estudios de laboratorio. Que aparezcan entradas
"α2" con un 100 % de identidad no es un error: los genes *HBA1* y *HBA2* son
dos copias en tándem que codifican exactamente la misma proteína. El único
representante de otra especie es el gorila, en el puesto 9, con un solo cambio
conservador (ácido glutámico por ácido aspártico, ambos ácidos).

También se aprecia que nr no es tan "no redundante" como su nombre indica:
agrupa las secuencias idénticas en una sola entrada, pero basta una mutación
puntual, una etiqueta distinta o un fragmento más largo para que aparezcan como
resultados separados. Un detalle curioso es la entrada 8 (globina C1), que
tiene un bitscore algo mayor que las mutantes y aun así queda por detrás. Es
una proteína más larga (177 aa) y el servidor del NCBI ajusta el E-value según
la composición y la longitud de cada secuencia. El orden de la lista lo marca
el E-value, no el bitscore.

Con este top 10 el "árbol de la vida" apenas tiene una rama (el gorila). Para
recorrerlo hace falta una base de datos sin tanta redundancia, que es lo que
aporta Swiss-Prot.

### Resultados en Swiss-Prot (local): los 10 mejores

| # | Especie | Identidad | Cobertura | Bitscore | E-value |
|---|---|---|---|---|---|
| 1 | *Homo sapiens* (la propia consulta) | 100,0 % | 100,0 % | 287,0 | 2,0·10⁻¹⁰⁰ |
| 2 | *Gorilla gorilla gorilla* (gorila) | 99,3 % | 99,3 % | 282,3 | 1,1·10⁻⁹⁸ |
| 3 | *Hylobates lar* (gibón) | 98,6 % | 100,0 % | 281,6 | 2,4·10⁻⁹⁸ |
| 4 | *Pongo pygmaeus* (orangután) | 97,9 % | 100,0 % | 281,2 | 3,6·10⁻⁹⁸ |
| 5 | *Semnopithecus entellus* (langur) | 97,9 % | 99,3 % | 278,9 | 3,0·10⁻⁹⁷ |
| 6 | *Macaca fuscata* (macaco japonés) | 97,2 % | 100,0 % | 278,9 | 3,3·10⁻⁹⁷ |
| 7 | *Ateles geoffroyi* (mono araña) | 96,5 % | 100,0 % | 277,3 | 1,1·10⁻⁹⁶ |
| 8 | *Hylobates lar* (segunda cadena α) | 96,5 % | 100,0 % | 277,3 | 1,3·10⁻⁹⁶ |
| 9 | *Mico argentatus* (tití plateado) | 97,2 % | 99,3 % | 276,9 | 1,4·10⁻⁹⁶ |
| 10 | *Chlorocebus aethiops* (mono verde) | 96,5 % | 100,0 % | 276,2 | 3,7·10⁻⁹⁶ |

### Recorriendo el árbol: un representante de cada grupo

De los **818 resultados significativos**, este es el mejor representante de
cada linaje de vertebrados:

| Grupo | Especie | Identidad con la α humana | E-value |
|---|---|---|---|
| Primates | Gorila | 99,3 % | 1·10⁻⁹⁸ |
| Mamíferos placentarios | Vaca · Caballo · Ratón · Perro | 88,0 % · 88,0 % · 85,9 % · 83,7 % | ~10⁻⁸⁷ – 10⁻⁸³ |
| Marsupiales | Canguro gris (*Macropus giganteus*) | 80,9 % | 3·10⁻⁷⁹ |
| Monotremas | Ornitorrinco | 72,3 % | 8·10⁻⁷³ |
| Aves | Pato · Gallina | 71,8 % · 70,4 % | ~10⁻⁷¹ – 10⁻⁶⁹ |
| Reptiles | Tortuga boba · Caimán · Víbora áspid | 68,1 % · 66,9 % · 64,5 % | 10⁻⁶⁵ – 10⁻⁵⁶ |
| Anfibios | *Xenopus laevis* · Tritón crestado | 63,4 % · 56,7 % | 10⁻⁶⁰ – 10⁻⁴⁸ |
| Peces óseos | Atún rojo · Carpín dorado | 55,3 % · 53,2 % | ~10⁻⁴⁸ |
| Sarcopterigios | Celacanto (*Latimeria chalumnae*) | 51,1 % | 2·10⁻⁴¹ |
| Peces cartilaginosos | Mielga (*Squalus acanthias*) | 50,0 % | 8·10⁻³⁷ |
| Agnatos | Lamprea de río (*Lampetra fluviatilis*) | 31,8 % | 6·10⁻¹⁶ |

### Los parientes dentro de casa: parálogos humanos

En la misma búsqueda aparecen otras globinas humanas, que no son la misma
proteína en otra especie (**ortólogos**) sino copias del gen ancestral dentro
de nuestro propio genoma (**parálogos**):

| Proteína humana | Identidad | E-value | Qué es |
|---|---|---|---|
| Hemoglobina theta-1 | 62,0 % | 6·10⁻⁵⁹ | Cadena tipo α de función poco conocida |
| Hemoglobina zeta | 59,9 % | 1·10⁻⁵⁶ | Cadena tipo α **embrionaria** |
| Hemoglobina mu | 45,4 % | 2·10⁻⁴⁰ | Cadena tipo α de expresión muy baja |
| Hemoglobina beta / delta | 43,4 % | 2·10⁻³² | Las cadenas que acompañan a la α en la hemoglobina adulta (HbA y HbA₂) |
| Hemoglobina gamma-1 | 41,4 % | 3·10⁻³¹ | Cadena **fetal** (HbF) |
| Hemoglobina épsilon | 39,0 % | 3·10⁻²⁷ | Cadena tipo β embrionaria |
| Citoglobina | 28,1 % | 4·10⁻¹⁴ | Globina de expresión general en los tejidos |
| Mioglobina | 27,5 % | 9·10⁻⁸ | Almacén de oxígeno del músculo |

### Interpretación

**La identidad cae de forma ordenada a medida que nos alejamos en el árbol.**
Leída de arriba abajo, la tabla de representantes reproduce el orden en que se
fueron separando los linajes de vertebrados: primates (~97-99 %), resto de
mamíferos placentarios (~84-88 %), marsupiales (81 %), monotremas (72 %),
aves y reptiles (~65-72 %), anfibios (~57-63 %), peces óseos y celacanto
(~51-55 %), tiburones (50 %) y, por último, la lamprea (32 %). Con una sola
proteína y sin construir ningún árbol filogenético formal, la secuencia ya
"cuenta" la historia evolutiva de los vertebrados. El caso del ornitorrinco
es ilustrativo: siendo un mamífero, su hemoglobina se parece menos a la
nuestra que la de un canguro, porque los monotremas se separaron antes que los
marsupiales.

**Hay que ser prudentes con los detalles finos.** El orden no es perfecto: el
ratón (85,9 %) queda por debajo de la vaca y el caballo (88 %) aunque los
roedores son parientes más cercanos de los primates. La identidad de una sola
proteína corta de 142 aminoácidos es un reloj molecular ruidoso, y cada linaje
evoluciona a su propio ritmo. Para resolver ramas cercanas hay que alinear
muchas secuencias y usar métodos filogenéticos, no solo la lista de BLAST.

**La lamprea marca el límite del grupo.** Lampreas y mixinos son los
vertebrados sin mandíbula, el linaje que se separó antes que todos los demás.
Además, los estudios filogenéticos apuntan a que su hemoglobina surgió de
forma independiente a partir de otra globina ancestral, y no de la misma línea
que nuestras cadenas α y β. De hecho, Swiss-Prot la anota simplemente como
*Globin*. Con un 32 % de identidad y un E-value de 10⁻¹⁶ la homología sigue
siendo clara, pero ya estamos en la "zona de penumbra" de la comparación de
secuencias.

**Los parálogos cuentan una segunda historia.** La hemoglobina adulta es un
tetrámero de dos cadenas α y dos β, y ambas proceden de la duplicación de un
gen ancestral. Por eso se parecen solo en un 43 %, menos que la α humana y la
α de un tiburón (50 %). Es decir, **la duplicación α/β ocurrió antes de que se
separaran los tiburones del resto de vertebrados**. Las cadenas embrionarias
(ζ, ε) y fetales (γ) permiten fabricar hemoglobinas con más afinidad por el
oxígeno en cada etapa del desarrollo. Más lejos aún quedan la mioglobina y la
citoglobina (27-28 %), que se separaron de la línea de las hemoglobinas mucho
antes. Es la misma conclusión que se intuía en el ejercicio 3: buena parte
de la complejidad biológica nace de **duplicar genes y especializar las
copias**.

**El E-value acompaña todo el tiempo.** Del 10⁻¹⁰⁰ de la propia proteína al
10⁻⁶ de las últimas mioglobinas, todos los resultados son significativos, pero
el E-value cae a medida que el parentesco se aleja. Junto con la cobertura
(prácticamente del 100 % en todos los ortólogos), confirma que se trata de
proteínas homólogas en toda su longitud y no de parecidos parciales.

---

## 7. Conclusiones

1. **Elegir el programa adecuado es la mitad del trabajo.** Cada ejercicio
   pedía una variante distinta (`blastn`, `blastx`, `tblastn` y `blastp`)
   según el tipo de consulta y de base de datos, y la elección viene dictada
   por la biología. Si no se conoce el marco de lectura, hay que traducir
   (`blastx`). Si se busca una proteína en un genoma, hay que traducir el
   genoma (`tblastn`).

2. **El E-value dice si un parecido es real, pero no lo dice todo.** En el
   ejercicio 1, todas las *Neisseria* eran significativas y la especie la
   decidía un único nucleótido. En el 2, un E-value "modesto" (10⁻⁸)
   escondía un 100 % de identidad sobre una consulta muy corta. Hay que leer
   siempre a la vez E-value, identidad y cobertura.

3. **La cobertura hay que interpretarla en contexto.** Una cobertura del
   *subject* del 3-4 % en los ejercicios 1 y 2 no es un mal resultado: es lo
   esperable al buscar un fragmento corto contra un gen completo.

4. **BLAST local frente a online.** La práctica ha ilustrado de primera mano
   lo que dice la teoría. Online no hay que instalar nada, pero se depende por
   completo de la cola del NCBI, que llegó a retener búsquedas durante horas.
   En local, la misma búsqueda 16S tardó menos de un segundo y dio resultados
   idénticos, y el `tblastn` contra el genoma humano completo, 32 segundos. A
   cambio, hay que descargar y mantener las bases de datos (unos 4 GB en esta
   práctica), y nr no es abordable en un equipo personal.

5. **Los resultados de BLAST cuentan historias evolutivas.** Los parálogos de
   la albúmina y de la oxitocina en el ejercicio 3, el gradiente de identidad
   a lo largo de los vertebrados y la familia de las globinas en el ejercicio 4
   muestran cómo la duplicación génica y la divergencia posterior han
   construido familias de proteínas con funciones especializadas.

---

## Anexo · Reproducibilidad

| Elemento | Versión / origen |
|---|---|
| Python | 3.11.5 (Anaconda) |
| Biopython | 1.88 |
| BLAST+ | 2.17.0 (x64-win64) |
| 16S_ribosomal_RNA | NCBI, `ftp.ncbi.nlm.nih.gov/blast/db/` (descarga del 25/11/2026) |
| Swiss-Prot | NCBI, `ftp.ncbi.nlm.nih.gov/blast/db/` (descarga del 25/11/2026) |
| Genoma humano | GRCh38.p14, `GCF_000001405.40` (NCBI RefSeq) |
| nr (ejercicio 4) | BLAST web del NCBI (BLASTP 2.18.0+), 02/12/2026, RID `H05PUBK1014` |
| Secuencias de proteína | UniProt: P02144, P02768, P01178, P69905 |

Todos los XML devueltos por BLAST y la salida por pantalla de cada script
están en `resultados/`, de modo que el análisis puede revisarse sin repetir
las búsquedas.
