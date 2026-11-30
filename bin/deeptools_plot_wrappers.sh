# Route deepTools plotting commands through a small Python adapter that wraps
# sample labels and doubles every Matplotlib text element before it is saved.
_DEEPTOOLS_PLOT_WRAPPER_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)

plotHeatmap() {
    python3 "${_DEEPTOOLS_PLOT_WRAPPER_DIR}/deeptools_plot_text.py" plotHeatmap "$@"
}

plotProfile() {
    python3 "${_DEEPTOOLS_PLOT_WRAPPER_DIR}/deeptools_plot_text.py" plotProfile "$@"
}

plotEnrichment() {
    python3 "${_DEEPTOOLS_PLOT_WRAPPER_DIR}/deeptools_plot_text.py" plotEnrichment "$@"
}
