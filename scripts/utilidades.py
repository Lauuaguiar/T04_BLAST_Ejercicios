"""
Funciones comunes a todos los ejercicios de la Hoja 3 (BLAST con Biopython).

La idea es no repetir en cada script la misma lógica:
  - lanzar BLAST online (NCBIWWW.qblast) y guardar el XML en disco,
  - lanzar BLAST local (BLAST+ por línea de órdenes, -outfmt 5),
  - leer el XML y calcular identidad, coberturas y huecos tal y como
    se explica en la sesión 04 (diapositivas 44-47).
"""

import os
import re
import shutil
import subprocess
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

from Bio.Blast import NCBIWWW
from Bio import SearchIO

# Carpeta raíz del proyecto (un nivel por encima de /scripts)
RAIZ = Path(__file__).resolve().parent.parent
DIR_RESULTADOS = RAIZ / "resultados"
DIR_DATOS = RAIZ / "datos"

# NCBI pide un correo de contacto para usar su API. Se lee de una variable
# de entorno para no dejar direcciones personales dentro del repositorio.
NCBIWWW.email = os.environ.get("NCBI_EMAIL", "")

# Ruta a los ejecutables de BLAST+ (carpeta /bin). Se puede sobrescribir con
# la variable de entorno BLAST_BIN; si no, se busca en el PATH.
BLAST_BIN = os.environ.get("BLAST_BIN", "")


URL_BLAST = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"

# Traducción de los nombres de parámetro de qblast a los de la API URL del NCBI
_PARAMETROS_API = {
    "hitlist_size": "HITLIST_SIZE",
    "expect": "EXPECT",
    "entrez_query": "ENTREZ_QUERY",
    "megablast": "MEGABLAST",
    "word_size": "WORD_SIZE",
    "matrix_name": "MATRIX_NAME",
}


def _peticion(parametros, intentos=10):
    """GET/POST al NCBI tolerante a cortes de red (reintenta con espera)."""
    datos = urllib.parse.urlencode(parametros).encode()
    for intento in range(1, intentos + 1):
        try:
            with urllib.request.urlopen(URL_BLAST, data=datos, timeout=120) as r:
                return r.read().decode("utf-8", errors="replace")
        except (urllib.error.URLError, OSError) as error:
            print(f"[online] Fallo de red ({error}); reintento {intento}/{intentos} en 60 s")
            time.sleep(60)
    raise ConnectionError("No ha sido posible contactar con el NCBI")


def blast_online(programa, base_datos, secuencia, archivo_xml, forzar=False, **opciones):
    """Lanza una búsqueda BLAST en el NCBI y vuelca el XML a disco.

    Es equivalente a NCBIWWW.qblast (que es lo que se ve en clase), pero
    separando las tres fases de la API del NCBI: enviar (Put), consultar el
    estado y descargar (Get). Así, si la búsqueda tarda horas en la cola del
    NCBI o se corta la conexión, no se pierde: el identificador de la búsqueda
    (RID) queda guardado en un .rid junto al XML y el script lo retoma.

    Si el XML ya existe no se vuelve a consultar al NCBI (salvo forzar=True).
    """
    archivo_xml = Path(archivo_xml)
    archivo_rid = archivo_xml.with_suffix(".rid")
    if archivo_xml.exists() and not forzar:
        print(f"[online] Reutilizando resultado guardado: {archivo_xml.name}")
        return archivo_xml
    archivo_xml.parent.mkdir(parents=True, exist_ok=True)

    if archivo_rid.exists() and not forzar:
        rid = archivo_rid.read_text().strip()
        print(f"[online] Retomando búsqueda pendiente RID={rid}")
    else:
        parametros = {"CMD": "Put", "PROGRAM": programa, "DATABASE": base_datos,
                      "QUERY": secuencia, "TOOL": "biopython"}
        if NCBIWWW.email:
            parametros["EMAIL"] = NCBIWWW.email
        for clave, valor in opciones.items():
            if isinstance(valor, bool):
                valor = "on" if valor else "off"
            parametros[_PARAMETROS_API.get(clave, clave.upper())] = valor
        print(f"[online] Enviando {programa} contra '{base_datos}' al NCBI...")
        respuesta = _peticion(parametros)
        rid = re.search(r"RID = (\S+)", respuesta).group(1)
        archivo_rid.write_text(rid)
        print(f"[online] Búsqueda en cola con RID={rid}")

    inicio = time.time()
    while True:
        info = _peticion({"CMD": "Get", "FORMAT_OBJECT": "SearchInfo", "RID": rid})
        estado = re.search(r"Status=(\w+)", info)
        estado = estado.group(1) if estado else "DESCONOCIDO"
        if estado == "READY":
            break
        if estado in ("FAILED", "UNKNOWN", "DESCONOCIDO"):
            archivo_rid.unlink(missing_ok=True)
            raise RuntimeError(f"El NCBI devolvió estado {estado} para RID={rid}")
        print(f"[online] RID={rid} en estado {estado} "
              f"({(time.time() - inicio) / 60:.0f} min de espera)")
        time.sleep(60)

    xml = _peticion({"CMD": "Get", "FORMAT_TYPE": "XML", "RID": rid})
    archivo_rid.unlink(missing_ok=True)
    # El NCBI puede dar la búsqueda por terminada (READY) y devolver un XML
    # vacío con el error dentro (p. ej. "CPU usage limit was exceeded" en
    # búsquedas muy costosas). No se guarda para no confundirlo con "sin hits".
    error = re.search(r"<Iteration_message>([^<]*Error[^<]*)</Iteration_message>", xml)
    if error:
        raise RuntimeError(f"El NCBI no completó la búsqueda RID={rid}: {error.group(1)}")
    archivo_xml.write_text(xml)
    print(f"[online] Respuesta recibida y guardada en {archivo_xml.name}")
    return archivo_xml


def ejecutable_blast(programa):
    """Devuelve la ruta al ejecutable de BLAST+ o lanza un error claro."""
    if BLAST_BIN:
        candidato = Path(BLAST_BIN) / programa
        for ruta in (candidato, candidato.with_suffix(".exe")):
            if ruta.exists():
                return str(ruta)
    encontrado = shutil.which(programa)
    if encontrado:
        return encontrado
    raise FileNotFoundError(
        f"No encuentro '{programa}'. Instala BLAST+ "
        "(https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/) "
        "y añade su carpeta bin al PATH o a la variable BLAST_BIN."
    )


def blast_local(programa, base_datos, archivo_consulta, archivo_xml, hilos=4, extra=None):
    """Ejecuta BLAST+ en local con salida XML (-outfmt 5)."""
    comando = [
        ejecutable_blast(programa),
        "-query", str(archivo_consulta),
        "-db", str(base_datos),
        "-out", str(archivo_xml),
        "-num_threads", str(hilos),
        "-outfmt", "5",
    ]
    if extra:
        comando += [str(x) for x in extra]
    # Se muestran las rutas relativas al proyecto (más legibles y sin datos del equipo)
    legible = [Path(c).name if i == 0 else c.replace(str(RAIZ), ".") for i, c in enumerate(comando)]
    print("[local] " + " ".join(legible))
    subprocess.run(comando, check=True)
    # BLAST+ anota la ruta absoluta de la base de datos en el XML; la dejamos
    # relativa al proyecto para que el resultado sea portable entre equipos.
    archivo_xml = Path(archivo_xml)
    archivo_xml.write_text(archivo_xml.read_text().replace(str(RAIZ), "."))
    return archivo_xml


def metricas_hsp(hsp, longitud_query, longitud_subject):
    """Calcula las métricas vistas en clase para un HSP de SearchIO."""
    return {
        "evalue": hsp.evalue,
        "score": hsp.bitscore_raw,
        "bitscore": hsp.bitscore,
        "identidades": hsp.ident_num,
        "longitud_aln": hsp.aln_span,
        "identidad_pct": 100 * hsp.ident_num / hsp.aln_span,
        "huecos": hsp.gap_num or 0,
        "huecos_pct": 100 * (hsp.gap_num or 0) / hsp.aln_span,
        "cobertura_query_pct": 100 * hsp.query_span / longitud_query,
        "cobertura_subject_pct": 100 * hsp.hit_span / longitud_subject,
        "marco_query": hsp.query_frame,
        "marco_hit": hsp.hit_frame,
        "query_inicio": hsp.query_start + 1,
        "query_fin": hsp.query_end,
    }


def imprimir_hits(query_result, n=10, ancho=80):
    """Imprime los n mejores hits de un QueryResult de SearchIO."""
    print(f"\nConsulta: {query_result.id} {query_result.description}".rstrip())
    print(f"Longitud de la consulta: {query_result.seq_len}")
    print(f"Hits encontrados: {len(query_result)}")
    if len(query_result) == 0:
        print("  (sin resultados significativos)")
        return []

    filas = []
    for i, hit in enumerate(query_result[:n], start=1):
        hsp = hit[0]  # el HSP de mayor puntuación de ese hit
        m = metricas_hsp(hsp, query_result.seq_len, hit.seq_len)
        filas.append((hit, m))
        print(f"\n#{i}  {hit.id}")
        print(f"    {hit.description[:ancho]}")
        print(f"    E-value: {m['evalue']:.2e} | Bitscore: {m['bitscore']:.1f} | Score: {m['score']}")
        print(f"    Identidad: {m['identidades']}/{m['longitud_aln']} ({m['identidad_pct']:.1f} %)"
              f" | Huecos: {m['huecos']} ({m['huecos_pct']:.1f} %)")
        print(f"    Cobertura query: {m['cobertura_query_pct']:.1f} %"
              f" | Cobertura subject: {m['cobertura_subject_pct']:.1f} %")
    return filas
