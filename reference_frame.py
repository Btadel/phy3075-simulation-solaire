"""
Utilitaires de changement de repere pour la comparaison avec Horizons.

Le projet integre actuellement des etats barycentriques 3D a l'epoque J2000.
La comparaison avec NASA JPL Horizons se fait le plus souvent en repere
heliocentrique, dans le plan ecliptique J2000.
"""

import numpy as np

from constantes import JD_J2000, SEUIL_REPERE_HELIOCENTRIQUE_M
from simulation import _trouver_corps


def bary_to_helio(corps_liste):
    """
    Convertit l'etat courant d'une liste de corps du repere barycentrique
    vers le repere heliocentrique.

    La transformation agit sur les positions et vitesses courantes :
    r_helio = r_bary - r_soleil
    v_helio = v_bary - v_soleil
    """
    if detect_frame(corps_liste) == "heliocentrique":
        return corps_liste

    soleil = _trouver_corps(corps_liste, "Soleil")
    position_soleil = np.asarray(soleil.position, dtype=float).copy()
    vitesse_soleil = np.asarray(soleil.vitesse, dtype=float).copy()

    for corps in corps_liste:
        corps.position = np.asarray(corps.position, dtype=float) - position_soleil
        corps.vitesse = np.asarray(corps.vitesse, dtype=float) - vitesse_soleil
        corps.repere = "heliocentrique"

    return corps_liste


def detect_frame(corps_liste):
    """
    Detecte si l'etat courant ressemble a un repere heliocentrique ou
    barycentrique a partir de la position du Soleil.
    """
    soleil = _trouver_corps(corps_liste, "Soleil")
    # Seuil 1e3 m = 1 km : en heliocentrique le Soleil est exactement a
    # l'origine (positions de l'ordre du micrometre apres bary_to_helio),
    # alors qu'en barycentrique il est a ~1e9 m du barycentre du systeme.
    # Cinq ordres de grandeur de marge rendent la detection robuste.
    if (np.abs(np.asarray(soleil.position, dtype=float)) < SEUIL_REPERE_HELIOCENTRIQUE_M).all():
        return "heliocentrique"
    return "barycentrique"


def normaliser_pour_horizons(corps_liste):
    """
    Normalise une liste de corps pour une comparaison directe avec Horizons.

    On applique le passage barycentrique vers heliocentrique. Les etats
    sont deja en ecliptique J2000 (meme repere que Horizons avec
    REF_PLANE='ECLIPTIC'), donc aucune rotation n'est necessaire.
    """
    corps_liste = bary_to_helio(corps_liste)

    for corps in corps_liste:
        corps.repere = "heliocentrique ecliptique J2000"

    return corps_liste
