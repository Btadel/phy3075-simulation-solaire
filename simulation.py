import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation

from plot_style import (
    appliquer_style_figure,configurer_axes_3d,couleurs_corps,sauvegarder_figure,styliser_axes,styliser_legende,theme_style,
)


from constantes import (
    G, GM_SOLEIL, UA, JOUR, ANNEE, MASSE_SOLEIL,
    NOMS_CORPS_SYSTEME_REDUIT,
    DONNEES_INITIALES_J2000,
    COEFFS_RUTH3_C, COEFFS_RUTH3_D,
    COEFF_YOSHIDA4_W1, COEFF_YOSHIDA4_W0,
    MASSE_JUPITER, MASSE_SONDE,
    RAYON_DEPART_FLYBY, RAYON_JUPITER_FLYBY,
    FENETRE_FLYBY_JOURS,
)


class Corps:
    def __init__(self, nom, masse, position, vitesse):
        position = np.array(position, dtype=float)
        vitesse = np.array(vitesse, dtype=float)

        if position.shape == (2,):
            position = np.append(position, 0.0)
        elif position.shape != (3,):
            raise ValueError("La position doit avoir 2 ou 3 composantes.")

        if vitesse.shape == (2,):
            vitesse = np.append(vitesse, 0.0)
        elif vitesse.shape != (3,):
            raise ValueError("La vitesse doit avoir 2 ou 3 composantes.")

        self.nom = nom
        self.masse = masse
        self.position = position  # en metres
        self.vitesse = vitesse  # en m/s
        self.acceleration = np.zeros(3, dtype=float)
        self.trajectoire = [self.position.copy()]


def _trouver_corps(corps_liste, nom):
    for corps in corps_liste:
        if corps.nom == nom:
            return corps
    raise ValueError(f"Corps introuvable : {nom}")


def _donnees_initiales_systeme_solaire():
    """Retourne les conditions initiales J2000 (definies dans constantes.py)."""
    return DONNEES_INITIALES_J2000



def _selectionner_donnees_systeme(mode, donnees_initiales):
    """
    Filtre les corps a partir d'un mode de systeme.
    """
    if mode == "etendu":
        return donnees_initiales
    if mode == "reduit":
        return [donnees for donnees in donnees_initiales if donnees["nom"] in NOMS_CORPS_SYSTEME_REDUIT]
    raise ValueError("mode doit etre 'reduit' ou 'etendu'.")


def creer_systeme_solaire(mode="etendu"):
    """
    Cree une liste de corps avec des conditions initiales 3D J2000.

    Les valeurs proviennent de NASA JPL Horizons (etat geometrique),
    a l'epoque exacte J2000 = JD 2451545.0 TDB
    (2000-01-01 12:00:00 TDB), dans le repere barycentrique
    du systeme solaire, plan ecliptique J2000.

    La table ci-dessous est exprimee en :
    - position_ua : UA
    - vitesse_ua_jour : UA/jour

    En interne, tout le projet doit utiliser :
    - position en m
    - vitesse en m/s
    - acceleration en m/s^2

    Parametres
    ----------
    mode : str
        'etendu' par defaut. Utilise 'reduit' pour garder seulement
        les corps planetaires principaux.
    """
    conversion_position = UA
    conversion_vitesse = UA / (24.0 * 3600.0)

    # Verification simple : 1 UA/jour vaut environ 1.731e6 m/s.
    if conversion_vitesse < 1.0e5:
        raise ValueError(
            "Conversion de vitesse invalide : les vitesses initiales doivent etre converties en m/s."
        )

    donnees_initiales = _selectionner_donnees_systeme(
        mode,
        _donnees_initiales_systeme_solaire(),
    )

    corps_liste = []

    for donnees in donnees_initiales:
        position = conversion_position * np.array(donnees["position_ua"], dtype=float)
        vitesse = conversion_vitesse * np.array(donnees["vitesse_ua_jour"], dtype=float)
        corps = Corps(donnees["nom"], donnees["masse"], position, vitesse)
        corps.repere = "barycentrique J2000"
        corps_liste.append(corps)

    return corps_liste


def creer_sonde_flyby():
    """
    Cree un scenario simple de flyby : Soleil + Jupiter + sonde.

    La sonde part de 1 UA avec un delta-v tangentielle calcule a partir
    d'un transfert de type Hohmann vers l'orbite de Jupiter.
    """
    masse_jupiter = MASSE_JUPITER
    masse_sonde = MASSE_SONDE
    rayon_depart = RAYON_DEPART_FLYBY
    rayon_jupiter = RAYON_JUPITER_FLYBY
    mu = G * MASSE_SOLEIL

    demi_grand_axe_transfert = 0.5 * (rayon_depart + rayon_jupiter)
    vitesse_depart = np.sqrt(mu * (2.0 / rayon_depart - 1.0 / demi_grand_axe_transfert))

    # Le temps de transfert fixe la phase initiale de Jupiter pour provoquer
    # un survol apres environ 2.7 ans.
    temps_transfert = np.pi * np.sqrt(demi_grand_axe_transfert ** 3 / mu)
    vitesse_jupiter = np.sqrt(mu / rayon_jupiter)
    vitesse_angulaire_jupiter = np.sqrt(mu / rayon_jupiter ** 3)
    angle_jupiter = (np.pi - vitesse_angulaire_jupiter * temps_transfert) % (2.0 * np.pi)

    position_relative_jupiter = rayon_jupiter * np.array(
        [np.cos(angle_jupiter), np.sin(angle_jupiter)],
        dtype=float,
    )
    vitesse_relative_jupiter = vitesse_jupiter * np.array(
        [-np.sin(angle_jupiter), np.cos(angle_jupiter)],
        dtype=float,
    )

    position_relative_sonde = np.array([rayon_depart, 0.0], dtype=float)
    vitesse_relative_sonde = np.array([0.0, vitesse_depart], dtype=float)

    masse_totale = MASSE_SOLEIL + masse_jupiter + masse_sonde
    position_soleil = -(
        masse_jupiter * position_relative_jupiter + masse_sonde * position_relative_sonde
    ) / masse_totale
    vitesse_soleil = -(
        masse_jupiter * vitesse_relative_jupiter + masse_sonde * vitesse_relative_sonde
    ) / masse_totale

    soleil = Corps("Soleil", MASSE_SOLEIL, position_soleil, vitesse_soleil)
    jupiter = Corps(
        "Jupiter",
        masse_jupiter,
        position_soleil + position_relative_jupiter,
        vitesse_soleil + vitesse_relative_jupiter,
    )
    sonde = Corps(
        "Sonde",
        masse_sonde,
        position_soleil + position_relative_sonde,
        vitesse_soleil + vitesse_relative_sonde,
    )

    return [soleil, jupiter, sonde]


# -----------------------------------------------------------------------
#  Calcul des forces gravitationnelles — version unifiee
# -----------------------------------------------------------------------

def calculer_accelerations(corps_liste):
    """
    Calcule l'acceleration gravitationnelle de chaque corps.

    Utilise la forme vectorielle directe a / r^3 pour eviter
    la normalisation intermediaire. Complexite : O(N^2).
    """
    for corps in corps_liste:
        corps.acceleration = np.zeros(3, dtype=float)

    nombre_corps = len(corps_liste)

    for i in range(nombre_corps):
        for j in range(i + 1, nombre_corps):
            corps_i = corps_liste[i]
            corps_j = corps_liste[j]

            vecteur_ij = corps_j.position - corps_i.position
            distance = np.linalg.norm(vecteur_ij)

            if distance == 0:
                continue

            # G * vec_r / r^3  (evite la division supplementaire par r)
            facteur = G / (distance ** 3)

            corps_i.acceleration += facteur * corps_j.masse * vecteur_ij
            corps_j.acceleration -= facteur * corps_i.masse * vecteur_ij


def accelerations_depuis_positions(positions, masses):
    """
    Calcule les accelerations a partir de listes de positions et masses.
    Utilisee par RK4 qui a besoin d'evaluer a en des points intermediaires.
    Complexite : O(N^2).
    """
    nombre_corps = len(positions)
    accelerations = [np.zeros(3, dtype=float) for _ in range(nombre_corps)]

    for i in range(nombre_corps):
        for j in range(i + 1, nombre_corps):
            vecteur_ij = positions[j] - positions[i]
            distance = np.linalg.norm(vecteur_ij)

            if distance == 0:
                continue

            facteur = G / (distance ** 3)
            accelerations[i] += facteur * masses[j] * vecteur_ij
            accelerations[j] -= facteur * masses[i] * vecteur_ij

    return accelerations


# -----------------------------------------------------------------------
#  Integrateurs
# -----------------------------------------------------------------------

def verlet_vitesse(corps_liste, pas_temps, enregistrer=True):
    """
    Integrateur de Verlet vitesse, symplectique d'ordre 2.

    Schema :
        v(t + dt/2) = v(t) + (dt/2) a(t)
        r(t + dt)   = r(t) + dt v(t + dt/2)
        a(t + dt)   = F(r(t + dt)) / m
        v(t + dt)   = v(t + dt/2) + (dt/2) a(t + dt)
    """
    # Acceleration au debut du pas : a(t)
    calculer_accelerations(corps_liste)

    demi_dt = 0.5 * pas_temps

    # Demi-pas de vitesse + pas de position
    for corps in corps_liste:
        corps.vitesse = corps.vitesse + demi_dt * corps.acceleration
        corps.position = corps.position + pas_temps * corps.vitesse

    # Nouvelles accelerations aux positions mises a jour
    calculer_accelerations(corps_liste)

    # Demi-pas de vitesse final
    for corps in corps_liste:
        corps.vitesse = corps.vitesse + demi_dt * corps.acceleration
        if enregistrer:
            corps.trajectoire.append(corps.position.copy())


def rk4_pas(corps_liste, pas_temps, enregistrer=True):
    """
    Integrateur de Runge-Kutta d'ordre 4.

    Precise mais non-symplectique : l'energie derive seculairement.
    Utile comme reference pour les tests de convergence.
    """
    positions_0 = [corps.position.copy() for corps in corps_liste]
    vitesses_0 = [corps.vitesse.copy() for corps in corps_liste]
    masses = [corps.masse for corps in corps_liste]

    k1_position = [vitesse.copy() for vitesse in vitesses_0]
    k1_vitesse = accelerations_depuis_positions(positions_0, masses)

    positions_1 = [
        position + 0.5 * pas_temps * derivee
        for position, derivee in zip(positions_0, k1_position)
    ]
    vitesses_1 = [
        vitesse + 0.5 * pas_temps * derivee
        for vitesse, derivee in zip(vitesses_0, k1_vitesse)
    ]
    k2_position = [vitesse.copy() for vitesse in vitesses_1]
    k2_vitesse = accelerations_depuis_positions(positions_1, masses)

    positions_2 = [
        position + 0.5 * pas_temps * derivee
        for position, derivee in zip(positions_0, k2_position)
    ]
    vitesses_2 = [
        vitesse + 0.5 * pas_temps * derivee
        for vitesse, derivee in zip(vitesses_0, k2_vitesse)
    ]
    k3_position = [vitesse.copy() for vitesse in vitesses_2]
    k3_vitesse = accelerations_depuis_positions(positions_2, masses)

    positions_3 = [
        position + pas_temps * derivee
        for position, derivee in zip(positions_0, k3_position)
    ]
    vitesses_3 = [
        vitesse + pas_temps * derivee
        for vitesse, derivee in zip(vitesses_0, k3_vitesse)
    ]
    k4_position = [vitesse.copy() for vitesse in vitesses_3]
    k4_vitesse = accelerations_depuis_positions(positions_3, masses)

    for index, corps in enumerate(corps_liste):
        corps.position = positions_0[index] + (pas_temps / 6.0) * (
            k1_position[index]
            + 2.0 * k2_position[index]
            + 2.0 * k3_position[index]
            + k4_position[index]
        )
        corps.vitesse = vitesses_0[index] + (pas_temps / 6.0) * (
            k1_vitesse[index]
            + 2.0 * k2_vitesse[index]
            + 2.0 * k3_vitesse[index]
            + k4_vitesse[index]
        )
        if enregistrer:
            corps.trajectoire.append(corps.position.copy())

    calculer_accelerations(corps_liste)


def euler_pas(corps_liste, pas_temps, enregistrer=True):
    """
    Integrateur d'Euler explicite, ordre 1.

    Ni symplectique ni precis. Utilise uniquement comme reference
    pour verifier l'ordre de convergence.
    """
    calculer_accelerations(corps_liste)

    for corps in corps_liste:
        nouvelle_position = corps.position + pas_temps * corps.vitesse
        corps.vitesse = corps.vitesse + pas_temps * corps.acceleration
        corps.position = nouvelle_position
        if enregistrer:
            corps.trajectoire.append(corps.position.copy())


def ruth3_pas(corps_liste, pas_temps, enregistrer=True):
    """
    Integrateur symplectique de Ruth d'ordre 3 (Ruth, 1983).

    Schema a 3 etages drift-kick avec coefficients asymetriques :

        c = [1,    -2/3,  2/3 ]
        d = [-1/24, 3/4,  7/24]

    A chaque etage k :
        r  <- r  + c_k * dt * v
        a  <- F(r) / m
        v  <- v  + d_k * dt * a

    Proprietes :
    - Symplectique : la derive d'energie reste bornee a long terme
      (comme Verlet, contrairement a RK4).
    - Ordre 3 : l'erreur locale est O(dt^4), l'erreur globale O(dt^3).
    - 3 evaluations de force par pas (contre 1 pour Verlet, 4 pour RK4).
    """
    # Coefficients de Ruth (1983) — asymetriques (definis dans constantes.py)
    for c_k, d_k in zip(COEFFS_RUTH3_C, COEFFS_RUTH3_D):
        # Drift : mise a jour des positions
        for corps in corps_liste:
            corps.position = corps.position + c_k * pas_temps * corps.vitesse

        # Kick : calcul des forces puis mise a jour des vitesses
        calculer_accelerations(corps_liste)
        for corps in corps_liste:
            corps.vitesse = corps.vitesse + d_k * pas_temps * corps.acceleration

    if enregistrer:
        for corps in corps_liste:
            corps.trajectoire.append(corps.position.copy())


def yoshida4_pas(corps_liste, pas_temps, enregistrer=True):
    """
    Integrateur symplectique de Yoshida d'ordre 4 (Yoshida, 1990).

    Construit comme la composition symetrique de 3 sous-pas de Verlet
    (leapfrog) avec des tailles ponderees :

        dt_1 = w_1 * dt,  dt_2 = w_0 * dt,  dt_3 = w_1 * dt

    ou les coefficients sont :

        w_1 =  1 / (2 - 2^{1/3})  ~  1.3512
        w_0 = -2^{1/3} / (2 - 2^{1/3})  ~ -1.7024

    La symetrie de la composition (w_1, w_0, w_1) garantit l'annulation
    des termes d'erreur impairs, ce qui donne un schema d'ordre 4.

    Proprietes :
    - Symplectique : derive d'energie bornee a long terme.
    - Ordre 4 : erreur globale O(dt^4), meme precision que RK4.
    - 3 evaluations de force par pas (contre 1 pour Verlet, 4 pour RK4).
    - Le sous-pas negatif w_0 peut reduire la stabilite si dt est trop grand.
    """
    # Coefficients de Yoshida (1990) — definis dans constantes.py
    sous_pas = [
        COEFF_YOSHIDA4_W1 * pas_temps,
        COEFF_YOSHIDA4_W0 * pas_temps,
        COEFF_YOSHIDA4_W1 * pas_temps,
    ]

    # Acceleration au debut du pas : a(t)
    calculer_accelerations(corps_liste)

    for dt_sous in sous_pas:
        demi_dt = 0.5 * dt_sous

        # Demi-kick
        for corps in corps_liste:
            corps.vitesse = corps.vitesse + demi_dt * corps.acceleration

        # Drift complet
        for corps in corps_liste:
            corps.position = corps.position + dt_sous * corps.vitesse

        # Nouvelles accelerations
        calculer_accelerations(corps_liste)

        # Demi-kick
        for corps in corps_liste:
            corps.vitesse = corps.vitesse + demi_dt * corps.acceleration

    if enregistrer:
        for corps in corps_liste:
            corps.trajectoire.append(corps.position.copy())

def calculer_energie(corps_liste):
    """
    Calcule l'energie mecanique totale :
    energie cinetique + energie potentielle gravitationnelle.
    """
    energie_cinetique = 0.0
    energie_potentielle = 0.0
    nombre_corps = len(corps_liste)

    for corps in corps_liste:
        energie_cinetique += 0.5 * corps.masse * np.dot(corps.vitesse, corps.vitesse)

    for i in range(nombre_corps):
        for j in range(i + 1, nombre_corps):
            corps_i = corps_liste[i]
            corps_j = corps_liste[j]
            distance = np.linalg.norm(corps_j.position - corps_i.position)

            if distance == 0:
                continue

            energie_potentielle -= G * corps_i.masse * corps_j.masse / distance

    return energie_cinetique + energie_potentielle


# -----------------------------------------------------------------------
#  Boucle de simulation principale
# -----------------------------------------------------------------------

def simuler(corps_liste, duree_annees, pas_jours, integrateur="verlet"):
    """
    Fait tourner la simulation et retourne (energies, temps).

    L'energie et le temps sont enregistres toutes les 10 etapes
    pour limiter l'usage memoire.

    Integrateurs disponibles : 'verlet', 'ruth3', 'yoshida4', 'rk4', 'euler'.
    """
    pas_temps = pas_jours * JOUR
    nombre_etapes = int(duree_annees * ANNEE / pas_temps)

    integrateurs_disponibles = {
        "verlet": verlet_vitesse,
        "ruth3": ruth3_pas,
        "yoshida4": yoshida4_pas,
        "rk4": rk4_pas,
        "euler": euler_pas,
    }
    if integrateur not in integrateurs_disponibles:
        raise ValueError(
            f"Integrateur inconnu : {integrateur!r}. "
            f"Choix : {list(integrateurs_disponibles.keys())}"
        )
    fonction_integrateur = integrateurs_disponibles[integrateur]

    energies = [calculer_energie(corps_liste)]
    temps = [0.0]

    for etape in range(1, nombre_etapes + 1):
        fonction_integrateur(corps_liste, pas_temps)

        if etape % 10 == 0:
            energies.append(calculer_energie(corps_liste))
            temps.append(etape * pas_temps / ANNEE)

    for corps in corps_liste:
        corps.duree_simulation_annees = duree_annees
        corps.pas_simulation_jours = pas_jours
        corps.integrateur_simulation = integrateur

    return np.array(energies), np.array(temps)


def simuler_flyby_jupiter(duree_annees=6, pas_jours=0.5, fenetre_jours=FENETRE_FLYBY_JOURS):
    """
    Simule un flyby de Jupiter et mesure la vitesse heliocentrique de la sonde
    avant et apres le survol.
    """
    corps_liste = creer_sonde_flyby()
    soleil = _trouver_corps(corps_liste, "Soleil")
    jupiter = _trouver_corps(corps_liste, "Jupiter")
    sonde = _trouver_corps(corps_liste, "Sonde")

    rayon_depart = np.linalg.norm(sonde.position - soleil.position)
    vitesse_depart = np.linalg.norm(sonde.vitesse - soleil.vitesse)
    delta_v_depart = vitesse_depart - np.sqrt(G * MASSE_SOLEIL / rayon_depart)

    pas_temps = pas_jours * JOUR
    duree_secondes = duree_annees * ANNEE
    temps_courant = 0.0

    temps = []
    distances_jupiter = []
    vitesses_heliocentriques = []

    # 1e-12 s : garde epsilon pour eviter une iteration supplementaire due
    # a l'arrondi flottant (duree ~ 1e8 s, precision relative ~ 1e-16).
    while temps_courant < duree_secondes - 1e-12:
        dt = min(pas_temps, duree_secondes - temps_courant)
        verlet_vitesse(corps_liste, dt)
        temps_courant += dt

        vitesse_relative_soleil = sonde.vitesse - soleil.vitesse
        distance_jupiter = np.linalg.norm(sonde.position - jupiter.position)

        temps.append(temps_courant / ANNEE)
        distances_jupiter.append(distance_jupiter / UA)
        vitesses_heliocentriques.append(np.linalg.norm(vitesse_relative_soleil))

    temps = np.array(temps)
    distances_jupiter = np.array(distances_jupiter)
    vitesses_heliocentriques = np.array(vitesses_heliocentriques)

    indice_flyby = int(np.argmin(distances_jupiter))
    temps_flyby = temps[indice_flyby]
    fenetre_annees = fenetre_jours / 365.25

    indice_avant = int(np.argmin(np.abs(temps - max(0.0, temps_flyby - fenetre_annees))))
    indice_apres = int(
        np.argmin(np.abs(temps - min(duree_annees, temps_flyby + fenetre_annees)))
    )

    vitesse_avant = vitesses_heliocentriques[indice_avant]
    vitesse_apres = vitesses_heliocentriques[indice_apres]

    # Dans le referentiel de Jupiter, la sonde echange surtout de la direction :
    # son moment angulaire autour de Jupiter reste presque conserve pendant
    # l'approche hyperbolique. En revenant au referentiel du Soleil, cette
    # rotation du vecteur vitesse permet a la sonde de recuperer une partie
    # du moment orbital de Jupiter, d'ou une vitesse heliocentrique plus grande.
    figure, axes = tracer_orbites(
        corps_liste,
        "Flyby gravitationnel de Jupiter",
        duree_annees=duree_annees,
        pas_jours=pas_jours,
        repere="barycentrique Soleil-Jupiter",
    )
    figure_diagnostics, axes_diagnostics = tracer_flyby_diagnostics(
        temps=temps,
        distances_jupiter_UA=distances_jupiter,
        vitesses_heliocentriques=vitesses_heliocentriques,
        temps_flyby_annees=temps_flyby,
        distance_minimale_UA=distances_jupiter[indice_flyby],
        vitesse_avant_m_s=vitesse_avant,
        vitesse_apres_m_s=vitesse_apres,
        gain_vitesse_m_s=vitesse_apres - vitesse_avant,
        temps_avant_annees=temps[indice_avant],
        temps_apres_annees=temps[indice_apres],
    )

    return {
        "corps_liste": corps_liste,
        "temps": temps,
        "distances_jupiter_UA": distances_jupiter,
        "vitesses_heliocentriques": vitesses_heliocentriques,
        "temps_flyby_annees": temps_flyby,
        "distance_minimale_UA": distances_jupiter[indice_flyby],
        "vitesse_avant_m_s": vitesse_avant,
        "vitesse_apres_m_s": vitesse_apres,
        "gain_vitesse_m_s": vitesse_apres - vitesse_avant,
        "delta_v_depart_m_s": delta_v_depart,
        "figure": figure,
        "axes": axes,
        "figure_diagnostics": figure_diagnostics,
        "axes_diagnostics": axes_diagnostics,
    }


# -----------------------------------------------------------------------
#  Fonctions utilitaires de tracage
# -----------------------------------------------------------------------

def _taille_marqueur_corps(nom, point_final=True):
    tailles = {
        "Soleil": 170 if point_final else 80,
        "Jupiter": 55 if point_final else 28,
        "Saturne": 50 if point_final else 26,
        "Uranus": 46 if point_final else 24,
        "Neptune": 44 if point_final else 22,
        "Terre": 42 if point_final else 22,
        "Lune": 28 if point_final else 14,
        "Venus": 38 if point_final else 20,
        "Mars": 36 if point_final else 18,
        "Mercure": 32 if point_final else 16,
        "Pluton": 26 if point_final else 13,
        "Ceres": 24 if point_final else 12,
        "Vesta": 24 if point_final else 12,
        "Pallas": 24 if point_final else 12,
        "Sonde": 22 if point_final else 12,
        "Asteroide": 20 if point_final else 10,
    }
    return tailles.get(nom, 30 if point_final else 16)


def _decalages_annotations():
    return {
        "Soleil": (12, 12),
        "Mercure": (8, -14),
        "Venus": (-34, 10),
        "Terre": (8, 12),
        "Lune": (-34, -14),
        "Mars": (10, -16),
        "Ceres": (8, 10),
        "Vesta": (-26, -14),
        "Pallas": (10, -14),
        "Jupiter": (10, 10),
        "Saturne": (10, -16),
        "Uranus": (10, 10),
        "Neptune": (10, -16),
        "Pluton": (10, 12),
        "Sonde": (10, 8),
        "Asteroide": (8, 8),
    }


def _taille_police_annotation(nom):
    if nom in {"Lune", "Ceres", "Vesta", "Pallas", "Pluton"}:
        return 8
    return 9


def _construire_sous_titre_orbites(mode, duree_annees=None, pas_jours=None, repere=None, zoom_interne=False):
    informations = []

    if duree_annees is not None:
        informations.append(f"Duree : {duree_annees:g} ans")
    if pas_jours is not None:
        informations.append(f"Pas : {pas_jours:g} jours")

    if repere:
        informations.append(f"Repere : {repere}")
    elif mode == "2d":
        informations.append("Projection : plan (x, y)")
    else:
        informations.append("Representation : 3D")

    if zoom_interne:
        informations.append("Zoom : planetes internes")

    return "  |  ".join(informations)


def _selection_corps_cadrage(corps_liste, zoom_interne):
    if not zoom_interne:
        return corps_liste

    noms_internes = {"Soleil", "Mercure", "Venus", "Terre", "Lune", "Mars", "Ceres", "Vesta", "Pallas"}
    corps_selectionnes = [corps for corps in corps_liste if corps.nom in noms_internes]
    return corps_selectionnes if corps_selectionnes else corps_liste


def _calculer_limites_orbites(corps_liste, mode="2d", zoom_interne=False):
    corps_cadres = _selection_corps_cadrage(corps_liste, zoom_interne)
    trajectoires = [np.array(corps.trajectoire, dtype=float) / UA for corps in corps_cadres if corps.trajectoire]

    if not trajectoires:
        raise ValueError("Aucune trajectoire disponible pour tracer les orbites.")

    toutes_positions = np.vstack(trajectoires)
    marge = 0.15 if zoom_interne else 0.08

    if mode == "2d":
        minimums = np.min(toutes_positions[:, :2], axis=0)
        maximums = np.max(toutes_positions[:, :2], axis=0)
        centre = 0.5 * (minimums + maximums)
        etendue = max(np.max(maximums - minimums), 1.0)
        demi_etendue = 0.5 * etendue * (1.0 + marge)

        return {
            "xlim": (centre[0] - demi_etendue, centre[0] + demi_etendue),
            "ylim": (centre[1] - demi_etendue, centre[1] + demi_etendue),
        }

    minimums = np.min(toutes_positions[:, :3], axis=0)
    maximums = np.max(toutes_positions[:, :3], axis=0)
    centre = 0.5 * (minimums + maximums)
    etendue = max(np.max(maximums - minimums), 1.0)
    demi_etendue = 0.5 * etendue * (1.0 + marge)

    return {
        "xlim": (centre[0] - demi_etendue, centre[0] + demi_etendue),
        "ylim": (centre[1] - demi_etendue, centre[1] + demi_etendue),
        "zlim": (centre[2] - demi_etendue, centre[2] + demi_etendue),
    }


def _appliquer_style_axes_orbites_2d(axes):
    style = theme_style("dark")
    styliser_axes(axes, theme="dark", aspect_egal=True)
    axes.set_xlabel("x [UA]", color=style["text_color"])
    axes.set_ylabel("y [UA]", color=style["text_color"])
    axes.axhline(0.0, color=style["text_color"], alpha=0.08, linewidth=0.8)
    axes.axvline(0.0, color=style["text_color"], alpha=0.08, linewidth=0.8)


def _appliquer_style_axes_orbites_3d(axes):
    style = theme_style("dark")
    configurer_axes_3d(axes, theme="dark")
    axes.set_xlabel("x [UA]", color=style["text_color"], labelpad=10)
    axes.set_ylabel("y [UA]", color=style["text_color"], labelpad=10)
    axes.set_zlabel("z [UA]", color=style["text_color"], labelpad=10)


def _annoter_corps_2d(axes, corps, position_ua, couleur):
    decalage_x, decalage_y = _decalages_annotations().get(corps.nom, (8, 8))
    axes.annotate(
        corps.nom,
        xy=(position_ua[0], position_ua[1]),
        xytext=(decalage_x, decalage_y),
        textcoords="offset points",
        color="white",
        fontsize=_taille_police_annotation(corps.nom),
        bbox={
            "boxstyle": "round,pad=0.2",
            "facecolor": "#08101f",
            "edgecolor": couleur,
            "alpha": 0.85,
        },
        arrowprops={
            "arrowstyle": "-",
            "color": couleur,
            "alpha": 0.65,
            "linewidth": 0.9,
        },
    )


def _annoter_corps_3d(axes, corps, position_ua, couleur):
    axes.text(
        position_ua[0],
        position_ua[1],
        position_ua[2],
        f" {corps.nom}",
        color="white",
        fontsize=_taille_police_annotation(corps.nom),
    )


def _ajouter_inset_interne(figure, corps_liste, couleurs):
    noms_internes = {"Soleil", "Mercure", "Venus", "Terre", "Lune", "Mars", "Ceres", "Vesta", "Pallas"}
    corps_internes = [corps for corps in corps_liste if corps.nom in noms_internes]

    if len(corps_internes) <= 1:
        return None

    axes_inset = figure.add_axes([0.14, 0.60, 0.26, 0.26])
    _appliquer_style_axes_orbites_2d(axes_inset)

    for corps in corps_internes:
        trajectoire = np.array(corps.trajectoire, dtype=float) / UA
        couleur = couleurs.get(corps.nom, "white")

        axes_inset.plot(
            trajectoire[:, 0],
            trajectoire[:, 1],
            color=couleur,
            linewidth=1.0,
            alpha=0.95,
        )
        axes_inset.scatter(
            trajectoire[0, 0],
            trajectoire[0, 1],
            s=_taille_marqueur_corps(corps.nom, point_final=False),
            facecolors="none",
            edgecolors=couleur,
            linewidths=1.0,
            alpha=0.9,
        )
        axes_inset.scatter(
            trajectoire[-1, 0],
            trajectoire[-1, 1],
            s=_taille_marqueur_corps(corps.nom, point_final=True),
            color=couleur,
            edgecolors="white" if corps.nom == "Soleil" else couleur,
            linewidths=0.6,
            zorder=3,
        )

    limites = _calculer_limites_orbites(corps_liste, mode="2d", zoom_interne=True)
    axes_inset.set_xlim(*limites["xlim"])
    axes_inset.set_ylim(*limites["ylim"])
    axes_inset.set_title("Zoom interne", color="white", fontsize=9, pad=6)
    axes_inset.set_xlabel("x [UA]", color="white", fontsize=8)
    axes_inset.set_ylabel("y [UA]", color="white", fontsize=8)
    axes_inset.tick_params(colors="white", labelsize=7)

    return axes_inset


def tracer_flyby_diagnostics(
    temps,
    distances_jupiter_UA,
    vitesses_heliocentriques,
    temps_flyby_annees,
    distance_minimale_UA,
    vitesse_avant_m_s,
    vitesse_apres_m_s,
    gain_vitesse_m_s,
    temps_avant_annees,
    temps_apres_annees,
):
    """
    Cree une figure de diagnostic physique du flyby.
    """
    figure, axes = plt.subplots(2, 1, figsize=(10, 8), sharex=True)
    appliquer_style_figure(figure, theme="light")
    axe_distance, axe_vitesse = axes

    temps = np.asarray(temps, dtype=float)
    distances_jupiter_UA = np.asarray(distances_jupiter_UA, dtype=float)
    vitesses_km_s = np.asarray(vitesses_heliocentriques, dtype=float) / 1e3
    vitesse_avant_km_s = vitesse_avant_m_s / 1e3
    vitesse_apres_km_s = vitesse_apres_m_s / 1e3
    gain_vitesse_km_s = gain_vitesse_m_s / 1e3

    axe_distance.plot(temps, distances_jupiter_UA, color="navy", linewidth=2.0, label="Distance sonde-Jupiter")
    axe_distance.axvline(temps_flyby_annees, color="crimson", linestyle="--", linewidth=1.4, label="Instant du flyby")
    axe_distance.scatter(temps_flyby_annees, distance_minimale_UA, color="crimson", s=50, zorder=4, label="Distance minimale")
    axe_distance.annotate(
        f"d_min = {distance_minimale_UA:.4f} UA",
        xy=(temps_flyby_annees, distance_minimale_UA),
        xytext=(12, 16),
        textcoords="offset points",
        fontsize=10,
        color="black",
        bbox={"boxstyle": "round,pad=0.25", "facecolor": "white", "edgecolor": "crimson", "alpha": 0.9},
        arrowprops={"arrowstyle": "->", "color": "crimson", "linewidth": 1.0},
    )
    axe_distance.set_title("Approche de Jupiter", fontsize=12)
    axe_distance.set_ylabel("Distance sonde-Jupiter [UA]")
    styliser_axes(axe_distance, theme="light")
    styliser_legende(axe_distance.legend(loc="upper right"), theme="light")

    axe_vitesse.plot(temps, vitesses_km_s, color="darkgreen", linewidth=2.0, label="Vitesse heliocentrique")
    axe_vitesse.axvline(temps_flyby_annees, color="crimson", linestyle="--", linewidth=1.4, label="Instant du flyby")
    axe_vitesse.scatter(temps_avant_annees, vitesse_avant_km_s, color="royalblue", s=45, zorder=4, label="Avant flyby")
    axe_vitesse.scatter(temps_apres_annees, vitesse_apres_km_s, color="darkorange", s=45, zorder=4, label="Apres flyby")
    axe_vitesse.annotate(
        f"Delta v = {gain_vitesse_km_s:.2f} km/s",
        xy=(temps_apres_annees, vitesse_apres_km_s),
        xytext=(12, -28),
        textcoords="offset points",
        fontsize=10,
        color="black",
        bbox={"boxstyle": "round,pad=0.25", "facecolor": "white", "edgecolor": "darkorange", "alpha": 0.9},
        arrowprops={"arrowstyle": "->", "color": "darkorange", "linewidth": 1.0},
    )
    resume = (
        f"t_flyby = {temps_flyby_annees:.2f} ans\n"
        f"v_avant = {vitesse_avant_km_s:.2f} km/s\n"
        f"v_apres = {vitesse_apres_km_s:.2f} km/s"
    )
    axe_vitesse.text(
        0.02, 0.97, resume, transform=axe_vitesse.transAxes, va="top", fontsize=10,
        bbox={"boxstyle": "round,pad=0.3", "facecolor": "#f7f7f7", "edgecolor": "#999999", "alpha": 0.95},
    )
    axe_vitesse.set_title("Gain de vitesse heliocentrique de la sonde", fontsize=12)
    axe_vitesse.set_xlabel("Temps [annees]")
    axe_vitesse.set_ylabel("Vitesse heliocentrique [km/s]")
    styliser_axes(axe_vitesse, theme="light")
    styliser_legende(axe_vitesse.legend(loc="best"), theme="light")

    figure.suptitle("Diagnostics physiques du flyby de Jupiter", fontsize=15, y=0.98)
    figure.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    sauvegarder_figure(figure, "diagnostic_flyby.png", theme="light")

    return figure, axes


def tracer_orbites(
    corps_liste,titre="Orbites",mode="2d",zoom_interne=False,duree_annees=None,pas_jours=None,repere=None,
):
    """
    Trace les trajectoires des corps en unites astronomiques.

    mode = "2d" : projection sur le plan (x, y)
    mode = "3d" : trace complete en 3D
    """
    couleurs = couleurs_corps()
    corps_reference = corps_liste[0] if corps_liste else None

    if corps_reference is not None:
        if duree_annees is None:
            duree_annees = getattr(corps_reference, "duree_simulation_annees", None)
        if pas_jours is None:
            pas_jours = getattr(corps_reference, "pas_simulation_jours", None)
        if repere is None:
            repere = getattr(corps_reference, "repere", None)

    sous_titre = _construire_sous_titre_orbites(
        mode, duree_annees=duree_annees, pas_jours=pas_jours, repere=repere, zoom_interne=zoom_interne,
    )
    figure = plt.figure(figsize=(10, 8))
    appliquer_style_figure(figure, theme="dark")
    axes_inset = None

    if mode == "2d":
        axes = figure.add_subplot(111)
        _appliquer_style_axes_orbites_2d(axes)

        for corps in corps_liste:
            trajectoire = np.array(corps.trajectoire, dtype=float) / UA
            couleur = couleurs.get(corps.nom, "white")

            axes.plot(
                trajectoire[:, 0], trajectoire[:, 1],
                color=couleur, linewidth=1.6 if corps.nom == "Soleil" else 1.3,
                alpha=0.95, label=corps.nom,
            )
            axes.scatter(
                trajectoire[0, 0], trajectoire[0, 1],
                s=_taille_marqueur_corps(corps.nom, point_final=False),
                facecolors="none", edgecolors=couleur, linewidths=1.2, alpha=0.9, zorder=3,
            )
            axes.scatter(
                trajectoire[-1, 0], trajectoire[-1, 1],
                color=couleur, s=_taille_marqueur_corps(corps.nom, point_final=True),
                edgecolors="white" if corps.nom == "Soleil" else couleur, linewidths=0.7, zorder=4,
            )
            _annoter_corps_2d(axes, corps, trajectoire[-1], couleur)

        limites = _calculer_limites_orbites(corps_liste, mode="2d", zoom_interne=zoom_interne)
        axes.set_xlim(*limites["xlim"])
        axes.set_ylim(*limites["ylim"])

        if not zoom_interne and any(
            corps.nom in {"Jupiter", "Saturne", "Uranus", "Neptune", "Pluton"}
            for corps in corps_liste
        ):
            axes_inset = _ajouter_inset_interne(figure, corps_liste, couleurs)

        legende = axes.legend(
            loc="upper left", bbox_to_anchor=(1.02, 1.0), title="Corps",
            fontsize=8 if len(corps_liste) > 8 else 9,
            ncol=2 if len(corps_liste) > 8 else 1,
        )
        styliser_legende(legende, theme="dark")

    elif mode == "3d":
        axes = figure.add_subplot(111, projection="3d")
        _appliquer_style_axes_orbites_3d(axes)

        for corps in corps_liste:
            trajectoire = np.array(corps.trajectoire, dtype=float) / UA
            couleur = couleurs.get(corps.nom, "white")

            axes.plot(
                trajectoire[:, 0], trajectoire[:, 1], trajectoire[:, 2],
                color=couleur, linewidth=1.6 if corps.nom == "Soleil" else 1.2, alpha=0.95, label=corps.nom,
            )
            axes.scatter(
                trajectoire[0, 0], trajectoire[0, 1], trajectoire[0, 2],
                s=_taille_marqueur_corps(corps.nom, point_final=False),
                facecolors="none", edgecolors=couleur, linewidths=1.0, alpha=0.9,
            )
            axes.scatter(
                trajectoire[-1, 0], trajectoire[-1, 1], trajectoire[-1, 2],
                color=couleur, s=_taille_marqueur_corps(corps.nom, point_final=True),
                edgecolors="white" if corps.nom == "Soleil" else couleur, linewidths=0.7,
            )
            _annoter_corps_3d(axes, corps, trajectoire[-1], couleur)

        limites = _calculer_limites_orbites(corps_liste, mode="3d", zoom_interne=zoom_interne)
        axes.set_xlim(*limites["xlim"])
        axes.set_ylim(*limites["ylim"])
        axes.set_zlim(*limites["zlim"])

        legende = axes.legend(
            loc="upper left", bbox_to_anchor=(1.02, 1.0), title="Corps",
            fontsize=8 if len(corps_liste) > 8 else 9,
            ncol=2 if len(corps_liste) > 8 else 1,
        )
        styliser_legende(legende, theme="dark")

    else:
        raise ValueError("mode doit etre '2d' ou '3d'.")

    figure.suptitle(titre, color="white", fontsize=15, y=0.97)

    if sous_titre:
        axes.set_title(sous_titre, color="#d8dfef", fontsize=10, pad=12)

    figure.text(
        0.12, 0.04,
        "Cercle vide : position initiale   |   Point plein : position finale",
        color="#d8dfef", fontsize=9,
    )
    figure.subplots_adjust(left=0.10, right=0.80, bottom=0.10, top=0.89)

    if mode == "2d":
        sauvegarder_figure(figure, "orbites.png", theme="dark")
    else:
        sauvegarder_figure(figure, "orbites_3d.png", theme="dark")

    return figure, axes


def animer_simulation(corps_liste, nb_frames):
    """
    Cree une animation des orbites a partir des trajectoires deja calculees.
    Sauvegarde le resultat en animation_orbites.gif.
    """
    if nb_frames <= 0:
        raise ValueError("nb_frames doit etre strictement positif.")

    longueurs_trajectoires = [len(corps.trajectoire) for corps in corps_liste]
    longueur_max = max(longueurs_trajectoires, default=0)

    if longueur_max == 0:
        raise ValueError("Aucune trajectoire disponible pour animer la simulation.")

    couleurs = couleurs_corps()
    figure, axes = plt.subplots(figsize=(8, 8))
    appliquer_style_figure(figure, theme="dark")
    _appliquer_style_axes_orbites_2d(axes)
    axes.set_title("Animation des orbites", color=theme_style("dark")["text_color"])

    trajets = [np.array(corps.trajectoire, dtype=float) for corps in corps_liste]
    toutes_positions = np.vstack(trajets)
    marge = 0.1
    xmin = np.min(toutes_positions[:, 0]) / UA
    xmax = np.max(toutes_positions[:, 0]) / UA
    ymin = np.min(toutes_positions[:, 1]) / UA
    ymax = np.max(toutes_positions[:, 1]) / UA
    etendue = max(xmax - xmin, ymax - ymin, 1.0)
    centre_x = 0.5 * (xmin + xmax)
    centre_y = 0.5 * (ymin + ymax)
    demi_etendue = 0.5 * etendue * (1.0 + marge)
    axes.set_xlim(centre_x - demi_etendue, centre_x + demi_etendue)
    axes.set_ylim(centre_y - demi_etendue, centre_y + demi_etendue)

    lignes = []
    points = []

    for corps in corps_liste:
        couleur = couleurs.get(corps.nom, "white")
        ligne, = axes.plot([], [], color=couleur, linewidth=1.0, alpha=0.8)
        point, = axes.plot([], [], "o", color=couleur, markersize=5, label=corps.nom)
        lignes.append(ligne)
        points.append(point)

    styliser_legende(axes.legend(), theme="dark")

    if nb_frames == 1:
        indices = [longueur_max - 1]
    else:
        indices = np.linspace(0, longueur_max - 1, nb_frames)

    def initialiser():
        for ligne, point in zip(lignes, points):
            ligne.set_data([], [])
            point.set_data([], [])
        return lignes + points

    def mettre_a_jour(frame):
        indice_frame = int(indices[frame])

        for ligne, point, trajectoire in zip(lignes, points, trajets):
            indice_corps = min(indice_frame, len(trajectoire) - 1)
            segment = trajectoire[: indice_corps + 1]

            ligne.set_data(segment[:, 0] / UA, segment[:, 1] / UA)
            point.set_data([segment[-1, 0] / UA], [segment[-1, 1] / UA])

        return lignes + points

    animation = FuncAnimation(
        figure,
        mettre_a_jour,
        frames=nb_frames,
        init_func=initialiser,
        interval=40,
        blit=True,
    )
    from constantes import DOSSIER_FIGURES
    DOSSIER_FIGURES.mkdir(parents=True, exist_ok=True)
    chemin_animation = DOSSIER_FIGURES / "animation_orbites.gif"
    animation.save(str(chemin_animation), writer="pillow", fps=20)

    return animation, figure, axes

