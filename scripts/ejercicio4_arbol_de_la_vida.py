"""
Ejercicio 4 - El árbol de la vida.

Partimos de la hemoglobina alfa humana (UniProt P69905, gen HBA1) y buscamos
con blastp en la base de datos nr del NCBI para ver cómo se conserva la
proteína transportadora de oxígeno entre vertebrados.

Detalle importante: si buscamos en nr sin más, los 10 primeros puestos se los
llevan copias casi idénticas de la propia proteína humana (variantes,
estructuras PDB, entradas redundantes) y de otros primates. Para que el
"árbol" tenga ramas, hacemos tres búsquedas:

  A) nr tal cual, los 10 mejores resultados (lo que pide el enunciado).
  B) nr excluyendo Homo sapiens, para ver qué especies aparecen primero.
  C) nr excluyendo mamíferos, para llegar a aves, reptiles, anfibios y peces.

Uso:
    python ejercicio4_arbol_de_la_vida.py            # nr, online (lo que pide el enunciado)
    python ejercicio4_arbol_de_la_vida.py --local    # complemento: Swiss-Prot en local
"""

import re
import sys
from concurrent.futures import ThreadPoolExecutor

from Bio import SearchIO, SeqIO

from utilidades import DIR_DATOS, DIR_RESULTADOS, blast_local, blast_online, imprimir_hits

FASTA_HBA = DIR_DATOS / "ej4_hemoglobina_alfa_humana.fasta"


def especie(descripcion):
    """Extrae la especie que NCBI pone entre corchetes al final del título."""
    encontradas = re.findall(r"\[([^\[\]]+)\]", descripcion)
    return encontradas[0] if encontradas else "desconocida"


def tabla_resumen(qr, titulo, n=10):
    print("\n" + "#" * 78)
    print(titulo)
    print("#" * 78)
    imprimir_hits(qr, n=n)
    print("\nResumen por especie:")
    print(f"{'Pos':>3}  {'Especie':<32} {'Ident.':>7} {'Cob. Q':>7} {'Bits':>6} {'E-value':>9}")
    for i, hit in enumerate(qr[:n], start=1):
        h = hit[0]
        print(f"{i:>3}  {especie(hit.description)[:32]:<32} "
              f"{100 * h.ident_num / h.aln_span:6.1f}% "
              f"{100 * h.query_span / qr.seq_len:6.1f}% "
              f"{h.bitscore:6.1f} {h.evalue:9.1e}")


def nombre_swissprot(descripcion):
    nombres = re.findall(r"Full=([^;\[]+)", descripcion)
    return nombres[0].strip() if nombres else descripcion.split(" [")[0]


def modo_local():
    """Complemento: el mismo blastp contra Swiss-Prot en local.

    Swiss-Prot tiene una entrada revisada por especie y proteína, así que en
    lugar de copias redundantes muestra directamente la diversidad de
    especies, y con suficientes resultados llega hasta los parálogos
    (globinas beta, mioglobinas...).
    """
    xml = blast_local(
        "blastp", DIR_DATOS / "swissprot" / "swissprot", FASTA_HBA,
        DIR_RESULTADOS / "ej4_blastp_swissprot_local.xml",
        extra=["-evalue", "1e-5", "-max_target_seqs", "1000"],
    )
    qr = SearchIO.read(xml, "blast-xml")
    tabla_resumen(qr, "LOCAL) blastp contra Swiss-Prot - 10 mejores resultados")

    print("\n" + "#" * 78)
    print(f"Todos los resultados significativos (E < 1e-5): {len(qr)}")
    print("#" * 78)
    print(f"{'Pos':>4}  {'Proteína':<38} {'Especie':<34} {'Ident.':>6} {'E-value':>9}")
    for i, hit in enumerate(qr, start=1):
        h = hit[0]
        print(f"{i:>4}  {nombre_swissprot(hit.description)[:38]:<38} "
              f"{especie(hit.description)[:34]:<34} "
              f"{100 * h.ident_num / h.aln_span:5.1f}% {h.evalue:9.1e}")


def main():
    registro = SeqIO.read(FASTA_HBA, "fasta")
    secuencia = str(registro.seq)
    print(f"Consulta: {registro.description}")
    print(f"Longitud: {len(secuencia)} aa\n{secuencia}")

    if "--local" in sys.argv:
        modo_local()
        return

    # Tres búsquedas contra nr. Se envían a la vez (en hilos) porque cada una
    # puede pasar mucho tiempo en la cola del NCBI.
    busquedas = [
        # A) Lo que pide el enunciado: blastp contra nr, 10 mejores
        ("A) blastp contra nr - 10 mejores resultados",
         "ej4_blastp_nr_online.xml", {}, 10),
        # B) Quitando la especie humana: ¿quién es nuestro pariente más cercano?
        ("B) blastp contra nr excluyendo Homo sapiens - 10 mejores",
         "ej4_blastp_nr_sin_humano_online.xml",
         {"entrez_query": "NOT Homo sapiens[organism]"}, 10),
        # C) Quitando todos los mamíferos: aves, reptiles, anfibios y peces
        ("C) blastp contra nr excluyendo mamíferos - 20 mejores",
         "ej4_blastp_nr_sin_mamiferos_online.xml",
         {"entrez_query": "NOT Mammalia[organism]"}, 20),
    ]
    with ThreadPoolExecutor(max_workers=3) as hilos:
        futuros = [
            hilos.submit(blast_online, "blastp", "nr", secuencia, DIR_RESULTADOS / xml,
                         hitlist_size=n, **filtro)
            for _, xml, filtro, n in busquedas
        ]
        archivos = [f.result() for f in futuros]

    for (titulo, _, _, n), xml in zip(busquedas, archivos):
        tabla_resumen(SearchIO.read(xml, "blast-xml"), titulo, n=n)


if __name__ == "__main__":
    main()
