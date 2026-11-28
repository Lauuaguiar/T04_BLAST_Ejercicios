"""
Ejercicio 1 - Alerta epidemiológica.

Tenemos un fragmento del ADN ribosomal 16S amplificado por PCR a partir del
líquido cefalorraquídeo de un paciente pediátrico con sospecha de meningitis
bacteriana. Hay que identificar la bacteria con blastn contra la base de
datos 16S_ribosomal_RNA, tanto online (NCBI) como en local (BLAST+).

Uso:
    python ejercicio1_alerta_epidemiologica.py            # online
    python ejercicio1_alerta_epidemiologica.py --local    # local
"""

import sys

from Bio import SearchIO

from utilidades import DIR_DATOS, DIR_RESULTADOS, blast_local, blast_online, imprimir_hits

# Muestra clínica de líquido cefalorraquídeo (LCR). En el enunciado viene con
# un espacio inicial; strip() lo elimina para no meter ruido en la consulta.
secuencia_paciente_lcr = " GACGGCAGCACAGAGAAGCTTGCTTCTCGGGTGGCGAGTGGCGAACGGGTGAGTAA".strip()

# Patógenos clásicos de la meningitis bacteriana (géneros)
PATOGENOS_MENINGITIS = {
    "Neisseria meningitidis": "meningococo",
    "Streptococcus pneumoniae": "neumococo",
    "Haemophilus influenzae": "Haemophilus",
    "Listeria monocytogenes": "Listeria",
    "Streptococcus agalactiae": "estreptococo del grupo B",
    "Escherichia coli": "E. coli K1",
}


def diagnostico(query_result):
    """Interpreta el mejor resultado en clave clínica."""
    if len(query_result) == 0:
        print("\nSin coincidencias: no se puede identificar el microorganismo.")
        return
    mejor = query_result[0]
    descripcion = mejor.description
    print("\n" + "=" * 70)
    print(f"Mejor coincidencia: {descripcion}")
    for especie, nombre in PATOGENOS_MENINGITIS.items():
        if especie in descripcion:
            print(f"DIAGNÓSTICO: {especie} ({nombre}).")
            print("¡ESTAMOS ANTE UNA EMERGENCIA VITAL! Iniciar antibioterapia empírica")
            print("y activar el protocolo de salud pública (quimioprofilaxis de contactos).")
            break
    else:
        print("El mejor resultado no corresponde a un patógeno meníngeo habitual.")
    print("=" * 70)

    # Con solo 56 nt, varias especies del mismo género pueden empatar.
    empatados = [h for h in query_result if h[0].bitscore == mejor[0].bitscore]
    if len(empatados) > 1:
        print(f"\nAviso: {len(empatados)} secuencias empatan con la máxima puntuación:")
        for h in empatados:
            print(f"   - {h.description[:75]}")


def main():
    modo_local = "--local" in sys.argv

    if modo_local:
        fasta = DIR_DATOS / "ej1_paciente_lcr.fasta"
        fasta.write_text(">paciente_LCR_16S\n" + secuencia_paciente_lcr + "\n")
        xml = blast_local(
            "blastn",
            DIR_DATOS / "16S_ribosomal_RNA" / "16S_ribosomal_RNA",
            fasta,
            DIR_RESULTADOS / "ej1_blastn_16S_local.xml",
            extra=["-task", "blastn", "-max_target_seqs", "10"],
        )
    else:
        # En la web del NCBI la base 16S de cepas tipo se llama así:
        xml = blast_online(
            "blastn",
            "rRNA_typestrains/16S_ribosomal_RNA",
            secuencia_paciente_lcr,
            DIR_RESULTADOS / "ej1_blastn_16S_online.xml",
            hitlist_size=10,
            megablast=False,  # blastn clásico: más sensible para una consulta corta
        )

    resultado = SearchIO.read(xml, "blast-xml")
    imprimir_hits(resultado, n=10)
    diagnostico(resultado)


if __name__ == "__main__":
    main()
