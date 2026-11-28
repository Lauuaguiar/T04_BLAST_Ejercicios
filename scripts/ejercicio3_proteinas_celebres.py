"""
Ejercicio 3 - Proteínas célebres contra el genoma humano.

Proteínas elegidas (FASTA descargados de UniProt, en datos/ej3_tres_proteinas.fasta):
  - Mioglobina   (P02144, gen MB)   -> almacén de oxígeno en el músculo.
  - Albúmina     (P02768, gen ALB)  -> proteína más abundante del plasma.
  - Oxitocina    (P01178, gen OXT)  -> hormona neurohipofisaria (precursor
                                       oxitocina-neurofisina 1).

Como la consulta es de PROTEÍNA y la base de datos es un GENOMA (nucleótidos),
el programa correcto es tblastn: traduce el genoma en sus 6 marcos y compara.

Para cumplir el requisito de "lanzar BLAST una sola vez", las tres proteínas
van juntas en un único FASTA multisecuencia: BLAST procesa cada registro como
una consulta independiente y devuelve un único XML con tres resultados.

Uso:
    python ejercicio3_proteinas_celebres.py --local    # contra GRCh38 descargado
    python ejercicio3_proteinas_celebres.py            # online (NCBI, RefSeq humano)

Preparación de la base de datos local (una sola vez, ver README):
    makeblastdb -in GRCh38.fna -dbtype nucl -out datos/genoma_humano/GRCh38 -parse_seqids
"""

import re
import sys
from collections import defaultdict

from Bio import SearchIO

from utilidades import DIR_DATOS, DIR_RESULTADOS, blast_local, blast_online

FASTA_CONSULTA = DIR_DATOS / "ej3_tres_proteinas.fasta"
BD_GENOMA_LOCAL = DIR_DATOS / "genoma_humano" / "GRCh38"


def nombre_cromosoma(descripcion):
    m = re.search(r"chromosome (\w+)", descripcion)
    return f"chr{m.group(1)}" if m else descripcion[:40]


def resumen_consulta(qr):
    """Resume dónde cae cada proteína en el genoma.

    En un genoma eucariota el gen está partido en exones, así que tblastn
    devuelve varios HSP sobre el mismo cromosoma: cada HSP es, en la práctica,
    un exón (o parte de él). Los agrupamos para reconstruir el gen.
    """
    print("\n" + "=" * 78)
    print(f"Consulta: {qr.id}")
    print(f"  {qr.description}")
    print(f"  Longitud: {qr.seq_len} aa | Secuencias genómicas con coincidencias: {len(qr)}")
    if len(qr) == 0:
        print("  Sin coincidencias.")
        return

    mejor = qr[0]
    hsps_buenos = [h for h in mejor.hsps if h.evalue < 1e-5]
    if not hsps_buenos:
        print("  Sin HSP significativos.")
        return

    print(f"\n  Mejor hit: {mejor.id}  ({nombre_cromosoma(mejor.description)})")
    print(f"  {mejor.description[:90]}")
    print(f"  HSP significativos (E < 1e-5): {len(hsps_buenos)}  (ordenados por posición)")

    # Una proteína humana buscada en el genoma humano debe encontrar SU gen.
    # Pero junto a él pueden aparecer genes parálogos vecinos (familias que se
    # duplicaron en tándem). Para separarlos usamos criterios biológicos:
    #   - los exones de un gen están todos en la MISMA hebra;
    #   - están juntos: tomamos como "ancla" los HSP de alta identidad (>=80 %)
    #     y aceptamos los que caen dentro de esa zona o a menos de 5 kb.
    identidad = lambda h: 100 * h.ident_num / h.aln_span
    inicio_de = lambda h: min(h.hit_start, h.hit_end)
    fin_de = lambda h: max(h.hit_start, h.hit_end)
    signo = lambda h: h.hit_frame > 0

    mejor_hsp = max(hsps_buenos, key=lambda h: h.bitscore)
    anclas = [h for h in hsps_buenos
              if signo(h) == signo(mejor_hsp) and identidad(h) >= 80] or [mejor_hsp]
    zona_ini = min(map(inicio_de, anclas)) - 5000
    zona_fin = max(map(fin_de, anclas)) + 5000

    cubiertos = set()
    propios, paralogos = [], []
    for h in sorted(hsps_buenos, key=inicio_de):
        es_propio = signo(h) == signo(mejor_hsp) and inicio_de(h) >= zona_ini and fin_de(h) <= zona_fin
        (propios if es_propio else paralogos).append(h)
        print(f"    aa {h.query_start + 1:>4}-{h.query_end:<4}  ->  "
              f"{inicio_de(h) + 1:,}-{fin_de(h):,} pb | marco {h.hit_frame:+d}"
              f" | id. {identidad(h):5.1f} % | E={h.evalue:.1e}"
              f"  [{'gen propio' if es_propio else 'otro gen (parálogo?)'}]")
    for h in propios:
        cubiertos.update(range(h.query_start, h.query_end))
    if propios:
        inicio = min(min(h.hit_start, h.hit_end) for h in propios)
        fin = max(max(h.hit_start, h.hit_end) for h in propios)
        hebra = "+" if propios[0].hit_frame > 0 else "-"
        print(f"  Gen propio: {len(propios)} HSP, {inicio + 1:,}-{fin:,} "
              f"({(fin - inicio) / 1000:.1f} kb, hebra {hebra})")
        print(f"  Cobertura de la proteína con esos HSP: {100 * len(cubiertos) / qr.seq_len:.1f} %")
    if paralogos:
        print(f"  HSP en otros genes de la zona (posibles parálogos): {len(paralogos)}")

    # Otras regiones del genoma con parecido (parálogos, pseudogenes...)
    otros = defaultdict(float)
    for hit in qr[1:]:
        otros[nombre_cromosoma(hit.description)] = max(otros[nombre_cromosoma(hit.description)],
                                                       hit[0].bitscore)
    if otros:
        print("  Otras regiones con similitud (mejor bitscore):",
              ", ".join(f"{c} ({b:.0f})" for c, b in list(otros.items())[:6]))


def main():
    modo_local = "--local" in sys.argv

    if modo_local:
        xml = blast_local(
            "tblastn",
            BD_GENOMA_LOCAL,
            FASTA_CONSULTA,                 # <- UNA sola ejecución, tres consultas
            DIR_RESULTADOS / "ej3_tblastn_genoma_humano_local.xml",
            hilos=8,
            extra=["-evalue", "1e-5", "-max_target_seqs", "10"],
        )
    else:
        # Online no existe un "genoma humano" preformateado accesible vía qblast,
        # así que usamos las secuencias genómicas RefSeq limitadas a Homo sapiens.
        xml = blast_online(
            "tblastn",
            "refseq_genomic",
            FASTA_CONSULTA.read_text(),      # <- UNA sola petición, tres consultas
            DIR_RESULTADOS / "ej3_tblastn_humano_online.xml",
            entrez_query="Homo sapiens[organism]",
            hitlist_size=10,
            expect=1e-5,
        )

    # SearchIO.parse (no read) porque el XML contiene varias consultas.
    for qr in SearchIO.parse(xml, "blast-xml"):
        resumen_consulta(qr)


if __name__ == "__main__":
    main()
