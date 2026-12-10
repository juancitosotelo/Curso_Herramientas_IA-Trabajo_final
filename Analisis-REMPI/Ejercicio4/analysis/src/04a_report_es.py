"""Informe final en español sobre el panel de análisis REMPI.

Ejecutar: python analysis/src/04a_report_es.py
"""
from __future__ import annotations

import sys
import textwrap
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C

INK = "#20242A"
BLUE = "#0B3D61"
MUTED = "#5F6B76"
PAGE = (8.27, 11.69)  # A4 vertical, pulgadas


class ReportPage:
    def __init__(self, pdf: PdfPages, title: str, subtitle: str = ""):
        self.fig = plt.figure(figsize=PAGE, facecolor="white")
        self.pdf = pdf
        self.y = 0.925
        self.fig.text(0.08, 0.955, title, fontsize=17, fontweight="bold", color=BLUE)
        if subtitle:
            self.fig.text(0.08, 0.925, subtitle, fontsize=10, color=MUTED)
            self.y = 0.895
        self.fig.text(0.08, 0.045,
                      "Análisis REMPI · informe final · generado por analysis/src/04a_report_es.py",
                      fontsize=7.5, color=MUTED)

    def space(self, amount: float = 0.018) -> None:
        self.y -= amount

    def heading(self, text: str) -> None:
        self.fig.text(0.08, self.y, text, fontsize=11.5, fontweight="bold", color=BLUE)
        self.y -= 0.028

    def para(self, text: str, size: float = 9.4, width: int = 108) -> None:
        for line in textwrap.wrap(text, width=width):
            if self.y < 0.075:
                raise RuntimeError("desbordamiento de página: acortar el informe")
            self.fig.text(0.08, self.y, line, fontsize=size, color=INK, va="top")
            self.y -= 0.0165
        self.y -= 0.010

    def bullet(self, text: str, size: float = 9.4, width: int = 104) -> None:
        lines = textwrap.wrap(text, width=width)
        self.fig.text(0.08, self.y, "•", fontsize=size, color=BLUE, va="top")
        for line in lines:
            self.fig.text(0.105, self.y, line, fontsize=size, color=INK, va="top")
            self.y -= 0.0165
        self.y -= 0.004

    def table(self, rows: list[tuple[str, str]], col: float = 0.40) -> None:
        for a, b in rows:
            self.fig.text(0.09, self.y, a, fontsize=9, fontweight="bold", color=INK, va="top")
            self.fig.text(0.09 + col, self.y, b, fontsize=9, color=INK, va="top")
            self.y -= 0.019
        self.y -= 0.008

    def close(self) -> None:
        self.pdf.savefig(self.fig)
        plt.close(self.fig)


def main() -> None:
    cfg = C.read_config()
    p = C.make_output_dirs(cfg)
    out = p["out"] / "REMPI_dashboard_report_ES.pdf"
    try:
        # Si el PDF está abierto en un visor, Windows bloquea la sobrescritura.
        with open(out, "ab"):
            pass
    except PermissionError:
        out = p["out"] / "REMPI_dashboard_report_ES_v2.pdf"
    with PdfPages(out) as pdf:

        # ---------------------------------------------------------------- página 1
        pg = ReportPage(pdf, "Espectros REMPI: análisis y panel interactivo")
        pg.heading("1. Objetivo")
        pg.para(
            "Construir una herramienta reproducible para organizar muchas medidas REMPI "
            "(ionización multipotónica resonante mejorada) tomadas en distintos días y horas, "
            "procesar los espectros automáticamente y hacerlos explorables en un único archivo "
            "HTML interactivo. El objetivo práctico es localizar primero las regiones de "
            "longitud de onda con señal real y los fragmentos (compuertas de masa) que las "
            "portan, y después abrir medidas concretas para inspeccionar cada paso del "
            "procesamiento. Los datos originales nunca se modifican.")
        pg.heading("2. Datos de entrada")
        pg.para(
            "La carpeta Ejercicio4 contiene carpetas por fecha (y un conjunto CNN_H2O) con una "
            " subcarpeta por hora de medida. Cada medida tiene cinco archivos: _CFG.txt (rango y "
            "paso de longitud de onda del láser, número de barridos declarado, tiempos de "
            "adquisición), _BOX.txt (compuertas temporales, inicio y fin en segundos), _SCN.dat "
            "(longitud de onda frente a señal para cada compuerta, un bloque por barrido), "
            "_ALL.dat (promedio de los barridos) y _AI.dat (potencia del láser en los mismos "
            "bloques). En la ejecución final había 74 medidas repartidas en 14 días, con entre "
            "dos y cinco compuertas por medida.")
        pg.heading("3. Flujo de procesamiento")
        pg.bullet(
            "Inventario (01_inventory.py): parsea todos los archivos CFG/BOX en manifest.csv, "
            "con día, hora, centros de las compuertas en microsegundos, cobertura espectral, "
            "número de barridos, fracción de NaN, decisiones de fondo y potencia, y banderas "
            "de control de calidad. Es el catálogo de qué se midió cada día.")
        pg.bullet(
            "Promediado y QC (02_process.py): promedia los barridos almacenados punto a punto "
            "en longitud de onda, conservando media, desviación estándar y número de puntos "
            "válidos; contrasta con _ALL.dat; mantiene los NaN como huecos (sin interpolar ni "
            "imputar).")
        pg.bullet(
            "Detección de fondo: una compuerta es candidata cuando MAD/mediana <= 0,05, su "
            "mediana es como máximo 1,2 veces la de la compuerta más baja y no está empatada "
            "con otra compuerta plana. Un único candidato se resta barrido a barrido; cero "
            "candidatos (todas las compuertas tienen señal) o varios empatados implican no "
            "restar y marcar para revisión. Se puede forzar un fondo conocido con la columna "
            "bkg_box de species_map.csv.")
        pg.bullet(
            "Potencia del láser: una traza es válida si su mediana es positiva, al menos el 90 % "
            "de las muestras son positivas y la tendencia (mediana móvil) cumple "
            "(p95−p5)/MAD(residuos) >= 3. Así se acepta una curva de potencia suave y se "
            "descartan trazas planas/ruidosas o con desplazamiento negativo. Si es válida, "
            "S_norm = S / (P / mediana(P)), enmascarando puntos con P < 0,20 × mediana(P).")
        pg.para(
            "Resultado de la ejecución final: 48 fondos restados, 15 casos sin fondo y 11 "
            "ambiguos; 30 de 74 trazas de potencia válidas. Todas las decisiones y banderas "
            "están en processing_log.csv y qc_report.md.")
        pg.close()

        # ---------------------------------------------------------------- página 2
        pg = ReportPage(pdf, "Cómo se construye y se usa el panel HTML")
        pg.heading("4. Arquitectura del archivo HTML")
        pg.para(
            "dashboard.html es un archivo único y autocontenido (unos 12 MB). Lo genera "
            "03_figures.py con Plotly: una barra compacta de campaña, una figura por tarjeta "
            "de medida, un gráfico de superposición y un mapa de señal por día, y una figura "
            "de auditoría de cuatro paneles por medida. Plotly.js se incluye una sola vez; "
            "CSS y un pequeño bloque JavaScript proporcionan la navegación. Los botones de "
            "día, los controles de vista, el selector de medida, los botones anterior/"
            "siguiente y los enlaces de la tabla de picos son controles HTML que llaman a "
            "Plotly.restyle para cambiar las trazas visibles. Se ocultan las barras de "
            "herramientas y las figuras se ajustan al ancho del navegador.")
        pg.heading("5. Mejor traza disponible en las vistas por día")
        pg.table([
            ("fondo + potencia", "traza normalizada por potencia (etiqueta: norm)"),
            ("solo fondo", "traza restada de fondo (etiqueta: sub)"),
            ("sin fondo", "traza cruda sea cual sea la potencia (etiqueta: raw)"),
            ("compuerta de fondo", "oculta en paneles procesados, conservada en crudos"),
        ])
        pg.heading("6. Vistas e interacciones")
        pg.bullet("Vista por día: tarjetas en una rejilla CSS (auto-fill, mínimo 360 px), "
                  "ordenadas por tiempo y separadas en un grupo procesado (norm/sub) y un "
                  "grupo crudo con fondo rayado. Cada tarjeta tiene una cabecera HTML y una "
                  "figura de 210 px con su propio rango de longitud de onda y un eje y que "
                  "empieza en 0; hay una leyenda HTML por grupo de compuertas. Al pulsar una "
                  "tarjeta se abre su vista de auditoría.")
        pg.bullet("Superposición: todas las trazas del día en un eje compartido para comparar "
                  "alturas y posiciones, con botones para mostrar solo norm, sub o raw y una "
                  "leyenda para aislar especies.")
        pg.bullet("Mapa de señal: mapa de calor de (S − mediana)/MAD por traza en bandas de "
                  "0,5 nm, con escala saturada en p95; los huecos de longitud de onda quedan "
                  "en blanco. Permite ver de un vistazo dónde aparecen rasgos intensos.")
        pg.bullet("Picos prominentes: máximos locales exploratorios por encima de mediana + "
                  "5 × MAD de cada traza (sin suavizado), con longitud de onda, altura y área "
                  "aproximada; el botón «ver» abre la medida correspondiente.")
        pg.bullet("Detalle de medida: barridos crudos promediados, señal restada de fondo, "
                  "potencia del láser y señal normalizada en cuatro paneles alineados, con "
                  "bandas de desviación estándar calculadas sobre el número real de barridos.")
        pg.para(
            "Los nombres de especies se introducen en species_map.csv; si no, se usa el centro "
            "temporal de la compuerta en microsegundos. El mapa actual contiene la medida "
            "confirmada del 22 de febrero de 2022 a las 11:53: bkg / 153 / 184.")
        pg.close()

        # ---------------------------------------------------------------- página 3
        pg = ReportPage(pdf, "Decisiones, limitaciones y reproducibilidad")
        pg.heading("7. Decisiones científicas y visuales")
        pg.bullet("Los ejes independientes en la vista por día son una decisión honesta para "
                  "comparar formas; el texto indica explícitamente que no se deben comparar "
                  "alturas. El modo superposición ofrece un eje común cuando sí importan "
                  "las alturas.")
        pg.bullet("El color sigue la paleta Okabe–Ito segura para daltonismo, con estilo de "
                  "línea y marcadores como señales redundantes; la compuerta de fondo siempre "
                  "es gris discontinua. Las etiquetas y los códigos norm/sub/raw hacen "
                  "explícito el estado de procesamiento.")
        pg.bullet("La incertidumbre es la desviación estándar entre los barridos realmente "
                  "almacenados; n se indica por medida. Los NaN son huecos, nunca se "
                  "interpolan. No se suavizan ni realzan las trazas; la detección de picos se "
                  "presenta como exploratoria, no como prueba de significancia.")
        pg.bullet("Cada PDF/PNG exportado lleva un manifiesto .export.json con ruta de datos "
                  "originales, transformaciones, umbrales, definición de incertidumbre, "
                  "versiones y ajustes de figura.")
        pg.heading("8. Limitaciones")
        pg.para(
            "La detección automática de fondo es conservadora: si varias compuertas son "
            "igualmente planas, se niega a restar en lugar de adivinar, por lo que esas medidas "
            "quedan crudas y marcadas. Muchas trazas de potencia son inservibles (desplazamiento "
            "negativo o ruido alrededor de cero) y no se dividen. Algunas medidas tienen mucha "
            "fracción de NaN o menos barridos de lo declarado en el CFG; todas figuran en el "
            "informe de QC. Estos casos requieren criterio experimental, por ejemplo mediante "
            "bkg_box o etiquetas de especies.")
        pg.heading("9. Reproducir y ampliar")
        pg.para(
            "Desde la carpeta Ejercicio4 ejecutar, en orden: python analysis\\src\\01_inventory.py, "
            "02_process.py, 03_figures.py, 04_report.py (informe en inglés) y 04a_report_es.py "
            "(este informe). Los umbrales están en analysis/config.toml; las etiquetas y "
            "correcciones en analysis/species_map.csv. analysis/README.md documenta formatos, "
            "banderas y comandos. El flujo usa Python 3.12 con NumPy, pandas, Matplotlib, "
            "Plotly y scipy, además de las habilidades scientific-visualization y "
            "exploratory-data-analysis instaladas.")
        pg.heading("10. Conclusión")
        pg.para(
            "El panel convierte un conjunto grande e irregular de medidas REMPI en una "
            "campaña navegable: identificar los días, recorrer un día completo para localizar "
            "señal y fragmentos, saltar a los rasgos destacados y examinar los pasos crudos y "
            "procesados de cualquier medida. Las decisiones son transparentes, los datos "
            "originales permanecen intactos y todo el análisis se reproduce con cinco scripts.")
        pg.para(
            "Las habilidades instaladas forman parte de Scientific Agent Skills: Kassis, T., "
            "Agarwal, V., He, Y., Patel, D., & Brueckner, A. M. (2026). Scientific Agent Skills: "
            "A Library of Procedural Knowledge for Research Agents. arXiv:2609.00065. "
            "https://doi.org/10.48550/arXiv.2609.00065", size=8.2)
        pg.close()

    print(f"informe: {out.relative_to(C.ANALYSIS_DIR)}")


if __name__ == "__main__":
    main()
