import matplotlib.pyplot as plt

from constantes import DPI_EXPORT, THEMES, COULEURS_CORPS


def theme_style(theme="light"):
    if theme not in THEMES:
        raise ValueError("theme doit etre 'light' ou 'dark'.")
    return THEMES[theme]


def couleurs_corps():
    return dict(COULEURS_CORPS)


def styliser_axes(axes, theme="light", grille=True, aspect_egal=False):
    style = theme_style(theme)
    axes.set_facecolor(style["axes_facecolor"])
    axes.tick_params(colors=style["text_color"])

    if aspect_egal:
        axes.set_aspect("equal", adjustable="box")

    if grille:
        axes.grid(True, which="both", color=style["grid_color"], alpha=0.28, linestyle=":", linewidth=0.8)

    for bord in axes.spines.values():
        bord.set_color(style["spine_color"])


def styliser_legende(legende, theme="light"):
    if legende is None:
        return None

    style = theme_style(theme)
    cadre = legende.get_frame()
    cadre.set_facecolor(style["legend_facecolor"])
    cadre.set_edgecolor(style["legend_edgecolor"])
    cadre.set_alpha(0.95)

    for texte in legende.get_texts():
        texte.set_color(style["text_color"])

    titre = legende.get_title()
    if titre is not None:
        titre.set_color(style["text_color"])

    return legende


def appliquer_style_figure(figure, theme="light"):
    style = theme_style(theme)
    figure.patch.set_facecolor(style["figure_facecolor"])
    return style


def sauvegarder_figure(figure, nom_fichier, theme="light", dpi=DPI_EXPORT):
    """
    Sauvegarde une figure dans le dossier `figures/` du projet.

    Le nom de fichier passe est interprete comme relatif au dossier
    `figures/`. Le dossier est cree automatiquement s'il n'existe pas.
    """
    from constantes import DOSSIER_FIGURES

    style = theme_style(theme)
    DOSSIER_FIGURES.mkdir(parents=True, exist_ok=True)
    chemin_complet = DOSSIER_FIGURES / nom_fichier
    figure.savefig(str(chemin_complet), dpi=dpi, facecolor=style["figure_facecolor"])


def configurer_axes_3d(axes, theme="dark"):
    style = theme_style(theme)
    axes.set_facecolor(style["axes_facecolor"])
    axes.tick_params(colors=style["text_color"])

    for axe in (axes.xaxis, axes.yaxis, axes.zaxis):
        try:
            axe.set_pane_color(plt.matplotlib.colors.to_rgba(style["axes_facecolor"], alpha=1.0))
        except AttributeError:
            pass

    try:
        axes.set_box_aspect((1.0, 1.0, 1.0))
    except AttributeError:
        pass
