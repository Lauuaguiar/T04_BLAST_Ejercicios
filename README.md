# T04 · Bioinformática en laboratorio · Hoja de ejercicios 3 (BLAST)

Resolución de los cuatro ejercicios de la Hoja 3 de la asignatura, dedicada a
BLAST con Biopython (Sesión 04). El razonamiento, los resultados y su
interpretación están en **[INFORME.md](INFORME.md)**.

| Ejercicio | Programa | Base de datos | Modo | Resultado |
|---|---|---|---|---|
| 1. Alerta epidemiológica | `blastn` | 16S_ribosomal_RNA | online y local | *Neisseria meningitidis* |
| 2. Caza de enzimas | `blastx` | Swiss-Prot | local | Taq polimerasa (*Thermus aquaticus*) |
| 3. Proteínas célebres | `tblastn` | Genoma humano GRCh38.p14 | local, una sola ejecución | *MB* (chr22), *ALB* (chr4), *OXT* (chr20) |
| 4. Árbol de la vida | `blastp` | nr (+ Swiss-Prot) | online (+ local) | Top 10 de nr: hemoglobina α humana y gorila; Swiss-Prot recorre los vertebrados |

## Estructura

```
T04_BLAST_Ejercicios/
├── INFORME.md                  Informe completo de la práctica
├── README.md                   Este archivo
├── requirements.txt
├── scripts/
│   ├── utilidades.py                       Funciones comunes (BLAST online/local, métricas)
│   ├── ejercicio1_alerta_epidemiologica.py blastn 16S   (online y --local)
│   ├── ejercicio2_caza_de_enzimas.py       blastx       (online y --local)
│   ├── ejercicio3_proteinas_celebres.py    tblastn      (--local y online)
│   └── ejercicio4_arbol_de_la_vida.py      blastp nr    (online)
├── datos/
│   ├── ej1_paciente_lcr.fasta              Secuencia 16S del paciente
│   ├── ej2_adn_geiser.fasta                ADN del géiser
│   ├── ej3_tres_proteinas.fasta            Mioglobina, albúmina y oxitocina (UniProt)
│   └── ej4_hemoglobina_alfa_humana.fasta   Hemoglobina alfa humana (UniProt P69905)
└── resultados/                 XML devueltos por BLAST y salida por pantalla de cada script
```

## Requisitos

- Python 3.9 o superior con Biopython (`pip install -r requirements.txt`).
- Para el modo local, [BLAST+](https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/)
  (probado con la versión 2.17.0). Hay que tener su carpeta `bin` en el `PATH`
  o indicarla en la variable de entorno `BLAST_BIN`.
- Opcional: la variable de entorno `NCBI_EMAIL` con un correo de contacto, que el
  NCBI recomienda para usar su API.

## Ejecución

Desde la carpeta `scripts/` (en PowerShell):

```powershell
$env:BLAST_BIN = "C:\ruta\a\ncbi-blast-2.17.0+\bin"
python ejercicio1_alerta_epidemiologica.py --local
python ejercicio1_alerta_epidemiologica.py           # misma búsqueda, online
python ejercicio2_caza_de_enzimas.py --local
python ejercicio3_proteinas_celebres.py --local
python ejercicio4_arbol_de_la_vida.py
python ejercicio4_arbol_de_la_vida.py --local   # complemento contra Swiss-Prot
```

Las búsquedas online guardan su XML en `resultados/`. Si el XML ya existe, el
script lo reutiliza en lugar de volver a consultar al NCBI; para repetir una
búsqueda basta con borrarlo. Si el NCBI tarda o se corta la conexión, el
identificador de la búsqueda (RID) queda en un fichero `.rid` y el script la
retoma al volver a ejecutarlo.

Si la cola del NCBI no deja completar una búsqueda (le pasó al ejercicio 4
contra nr), se puede lanzar desde la web de BLAST y descargar su XML con el
RID; guardado con el nombre que espera el script, este lo procesa igual:

```powershell
curl.exe -o ..\resultados\ej4_blastp_nr_online.xml "https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Get&FORMAT_TYPE=XML&RID=<RID>"
esultadosej4_blastp_nr_online.xml "https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Get&FORMAT_TYPE=XML&RID=<RID>"
```

## Bases de datos locales

No se suben al repositorio por su tamaño (están en `.gitignore`). Para
prepararlas, desde la carpeta `datos/` y con BLAST+ instalado:

```powershell
# Ejercicio 1: ARN ribosomal 16S (73 MB)
mkdir 16S_ribosomal_RNA; cd 16S_ribosomal_RNA
curl.exe -O https://ftp.ncbi.nlm.nih.gov/blast/db/16S_ribosomal_RNA.tar.gz
tar -xzf 16S_ribosomal_RNA.tar.gz; cd ..

# Ejercicio 2: Swiss-Prot (225 MB)
mkdir swissprot; cd swissprot
curl.exe -O https://ftp.ncbi.nlm.nih.gov/blast/db/swissprot.tar.gz
tar -xzf swissprot.tar.gz; cd ..

# Ejercicio 3: genoma humano GRCh38.p14 (973 MB comprimido, ~3 GB descomprimido)
mkdir genoma_humano; cd genoma_humano
curl.exe -O https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_genomic.fna.gz
# Descomprimir con 7-Zip o, desde Git Bash: gzip -d GCF_000001405.40_GRCh38.p14_genomic.fna.gz
makeblastdb -in GCF_000001405.40_GRCh38.p14_genomic.fna -dbtype nucl -out GRCh38 -parse_seqids
```
