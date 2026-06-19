import numpy as np
import matplotlib.pyplot as plt

from plot_style import appliquer_style_figure, sauvegarder_figure, styliser_axes, styliser_legende, theme_style
from simulation import ANNEE, G, MASSE_SOLEIL, UA, Corps, _trouver_corps, creer_systeme_solaire, verlet_vitesse


def _etat_relatif_asteroide(corps_liste):
    soleil = _trouver_corps(corps_liste, "Soleil")
    asteroide = _trouver_corps(corps_liste, "Asteroide")
    position_relative = asteroide.position - soleil.position
    vitesse_relative = asteroide.vitesse - soleil.vitesse
    return position_relative, vitesse_relative


def creer_asteroide(rayon_UA):
    """
    Cree un systeme Soleil + Jupiter + asteroide place a `rayon_UA`.
    """
    systeme_solaire = creer_systeme_solaire()
    jupiter_source = _trouver_corps(systeme_solaire, "Jupiter")

    masse_jupiter = jupiter_source.masse
    masse_asteroide = 1.0e15
    masse_totale = MASSE_SOLEIL + masse_jupiter + masse_asteroide

    position_relative_jupiter = jupiter_source.position.copy()
    vitesse_relative_jupiter = jupiter_source.vitesse.copy()
    position_relative_asteroide = np.array([rayon_UA * UA, 0.0, 0.0], dtype=float)
    vitesse_circulaire = np.sqrt(G * MASSE_SOLEIL / (rayon_UA * UA))
    vitesse_relative_asteroide = np.array([0.0, vitesse_circulaire, 0.0], dtype=float)

    position_soleil = -(
        masse_jupiter * position_relative_jupiter + masse_asteroide * position_relative_asteroide
    ) / masse_totale
    vitesse_soleil = -(
        masse_jupiter * vitesse_relative_jupiter + masse_asteroide * vitesse_relative_asteroide
    ) / masse_totale

    soleil = Corps("Soleil", MASSE_SOLEIL, position_soleil, vitesse_soleil)
    jupiter = Corps(
        "Jupiter",
        masse_jupiter,
        position_soleil + position_relative_jupiter,
        vitesse_soleil + vitesse_relative_jupiter,
    )
    asteroide = Corps(
        "Asteroide",
        masse_asteroide,
        position_soleil + position_relative_asteroide,
        vitesse_soleil + vitesse_relative_asteroide,
    )

    return [soleil, jupiter, asteroide]


def simuler_avec_poincare(corps_liste, duree_annees=200, pas_jours=0.5):
    """
    Simule le systeme et enregistre (x, vx) lorsque y passe par 0 vers le haut.
    La section est construite en coordonnees heliocentriques par interpolation lineaire.
    """
    pas_temps = pas_jours * 24 * 3600
    duree_secondes = duree_annees * ANNEE

    position_precedente, vitesse_precedente = _etat_relatif_asteroide(corps_liste)
    temps_courant = 0.0

    sections_x = []
    sections_vx = []
    temps_sections = []

    while temps_courant < duree_secondes - 1e-12:
        dt = min(pas_temps, duree_secondes - temps_courant)
        verlet_vitesse(corps_liste, dt)

        position_courante, vitesse_courante = _etat_relatif_asteroide(corps_liste)

        if position_precedente[1] < 0.0 and position_courante[1] >= 0.0:
            delta_y = position_courante[1] - position_precedente[1]

            if delta_y != 0.0:
                fraction = -position_precedente[1] / delta_y
                x_interp = position_precedente[0] + fraction * (
                    position_courante[0] - position_precedente[0]
                )
                vx_interp = vitesse_precedente[0] + fraction * (
                    vitesse_courante[0] - vitesse_precedente[0]
                )
                vy_interp = vitesse_precedente[1] + fraction * (
                    vitesse_courante[1] - vitesse_precedente[1]
                )

                if vy_interp > 0.0:
                    sections_x.append(x_interp / UA)
                    sections_vx.append(vx_interp / 1000.0)
                    temps_sections.append((temps_courant + fraction * dt) / ANNEE)

        position_precedente = position_courante
        vitesse_precedente = vitesse_courante
        temps_courant += dt

    return np.array(sections_x), np.array(sections_vx), np.array(temps_sections)


def etude_stabilite(rayons_UA=None):
    """
    Trace les sections de Poincare pour plusieurs rayons, utiles pour sonder
    les zones proches des lacunes de Kirkwood.
    """
    if rayons_UA is None:
        rayons_UA = [2.5, 2.8, 3.0, 3.28, 3.5, 4.0]

    couleurs = plt.cm.plasma(np.linspace(0.1, 0.9, len(rayons_UA)))
    figure, axes = plt.subplots(figsize=(10, 8))
    appliquer_style_figure(figure, theme="dark")
    styliser_axes(axes, theme="dark")
    style_dark = theme_style("dark")

    resultats = {}

    for rayon_UA, couleur in zip(rayons_UA, couleurs):
        corps_liste = creer_asteroide(rayon_UA)
        section_x, section_vx, temps_sections = simuler_avec_poincare(corps_liste)

        if len(section_x) > 0:
            axes.scatter(
                section_x,
                section_vx,
                s=3,
                color=couleur,
                alpha=0.7,
                label=f"{rayon_UA:.2f} UA",
            )

        resultats[rayon_UA] = {
            "x": section_x,
            "vx": section_vx,
            "temps": temps_sections,
        }

    axes.set_title("Sections de Poincare pres des lacunes de Kirkwood", color=style_dark["text_color"])
    axes.set_xlabel("x [UA]", color=style_dark["text_color"])
    axes.set_ylabel("vx [km/s]", color=style_dark["text_color"])
    handles, _ = axes.get_legend_handles_labels()
    if handles:
        styliser_legende(axes.legend(), theme="dark")
    figure.tight_layout()
    sauvegarder_figure(figure, "poincare.png", theme="dark")

    return resultats, figure, axes


def sensibilite_conditions_initiales(rayon_UA, duree_annees=100, pas_jours=0.5):
    """
    Suit la divergence entre deux asteroides separes initialement de 1e-6 UA.
    """
    systeme_1 = creer_asteroide(rayon_UA)
    systeme_2 = creer_asteroide(rayon_UA)

    asteroide_2 = _trouver_corps(systeme_2, "Asteroide")
    asteroide_2.position[0] += 1e-6 * UA
    asteroide_2.trajectoire = [asteroide_2.position.copy()]

    pas_temps = pas_jours * 24 * 3600
    duree_secondes = duree_annees * ANNEE
    temps_courant = 0.0

    ecarts = []
    temps = []

    while temps_courant < duree_secondes - 1e-12:
        dt = min(pas_temps, duree_secondes - temps_courant)
        verlet_vitesse(systeme_1, dt)
        verlet_vitesse(systeme_2, dt)
        temps_courant += dt

        position_1, _ = _etat_relatif_asteroide(systeme_1)
        position_2, _ = _etat_relatif_asteroide(systeme_2)
        ecarts.append(np.linalg.norm(position_2 - position_1) / UA)
        temps.append(temps_courant / ANNEE)

    ecarts = np.array(ecarts)
    temps = np.array(temps)

    figure, axes = plt.subplots(figsize=(10, 4.5))
    appliquer_style_figure(figure, theme="light")
    axes.semilogy(temps, ecarts, color="limegreen", linewidth=1.2)
    axes.set_xlabel("Temps [annees]")
    axes.set_ylabel("|delta r(t)| [UA]")
    axes.set_title(f"Sensibilite aux conditions initiales a {rayon_UA:.2f} UA")
    styliser_axes(axes, theme="light")
    figure.tight_layout()
    sauvegarder_figure(figure, "sensibilite_CI.png", theme="light")

    return {
        "temps": temps,
        "ecarts": ecarts,
        "figure": figure,
        "axes": axes,
    }
