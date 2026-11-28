"""
Ejercicio 2 - La caza de enzimas industriales.

Nos llega ADN crudo de una bacteria de los géiseres de Yellowstone. No sabemos
qué gen es, ni en qué hebra está, ni en qué marco de lectura se lee.

Eso significa que hay SEIS posibles traducciones (3 marcos en la hebra directa
y 3 en la complementaria). La herramienta adecuada es blastx: traduce la
consulta de nucleótidos en los seis marcos y compara cada traducción contra
una base de datos de proteínas.

Uso:
    python ejercicio2_caza_de_enzimas.py            # online (swissprot)
    python ejercicio2_caza_de_enzimas.py --local    # local  (swissprot)
"""

import re
import sys

from Bio import SearchIO
from Bio.Seq import Seq

from utilidades import DIR_DATOS, DIR_RESULTADOS, blast_local, blast_online, imprimir_hits

# ADN ambiental extraído de una fuente termal (secuencia codificante cruda)
adn_geiser = "CTCTCCTGGGACCTGGCCAAGGTGCGCACCGACCTGCCCCTGGAGGTGGACTTCGCCAAAAGGCGGGAGC"


def seis_marcos(adn):
    """Traduce la secuencia en los 6 marcos de lectura posibles."""
    marcos = {}
    directa = Seq(adn)
    reversa = directa.reverse_complement()
    for desfase in range(3):
        for signo, hebra in (("+", directa), ("-", reversa)):
            trozo = hebra[desfase:]
            trozo = trozo[: len(trozo) - len(trozo) % 3]  # múltiplo de 3
            marcos[f"{signo}{desfase + 1}"] = str(trozo.translate())
    return dict(sorted(marcos.items(), key=lambda kv: (kv[0][0] == "-", kv[0])))


def main():
    modo_local = "--local" in sys.argv

    # 1) Exploración previa: ¿qué marcos están libres de codones de parada?
    print(f"Secuencia de partida: {len(adn_geiser)} nt, "
          f"GC = {100 * (adn_geiser.count('G') + adn_geiser.count('C')) / len(adn_geiser):.1f} %")
    print("\nTraducción en los 6 marcos de lectura ('*' = codón de parada):")
    for marco, proteina in seis_marcos(adn_geiser).items():
        print(f"  {marco}: {proteina}   paradas={proteina.count('*')}")

    # 2) Búsqueda con blastx (él mismo prueba los 6 marcos)
    if modo_local:
        fasta = DIR_DATOS / "ej2_adn_geiser.fasta"
        fasta.write_text(">adn_geiser_yellowstone\n" + adn_geiser + "\n")
        xml = blast_local(
            "blastx",
            DIR_DATOS / "swissprot" / "swissprot",
            fasta,
            DIR_RESULTADOS / "ej2_blastx_swissprot_local.xml",
            extra=["-max_target_seqs", "10"],
        )
    else:
        xml = blast_online(
            "blastx",
            "swissprot",
            adn_geiser,
            DIR_RESULTADOS / "ej2_blastx_swissprot_online.xml",
            hitlist_size=10,
        )

    resultado = SearchIO.read(xml, "blast-xml")
    filas = imprimir_hits(resultado, n=10)

    if filas:
        mejor_hit, m = filas[0]
        # Formato Swiss-Prot: "RecName: Full=...; AltName: Full=... [Organismo]"
        descripcion = mejor_hit.description
        nombres = re.findall(r"Full=([^;\[]+)", descripcion)
        organismo = re.findall(r"\[([^\[\]]+)\]", descripcion)
        nombre = nombres[0].strip() if nombres else descripcion
        if len(nombres) > 1:
            nombre += f" ({nombres[1].strip()})"
        print("\n" + "=" * 70)
        print(f"PROTEÍNA DESCUBIERTA: {nombre}")
        if organismo:
            print(f"Organismo: {organismo[0]}")
        print(f"Accesión: {mejor_hit.accession if hasattr(mejor_hit, 'accession') else mejor_hit.id}")
        print(f"Marco de lectura en el que aparece: {m['marco_query']:+d}")
        print(f"Identidad {m['identidad_pct']:.1f} % | E-value {m['evalue']:.2e}")
        print("=" * 70)


if __name__ == "__main__":
    main()
