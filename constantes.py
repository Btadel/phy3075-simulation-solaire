"""
Constantes physiques, numeriques et graphiques du projet PHY3075.

Ce module centralise toutes les valeurs hardcodees du projet :
- Chemins du projet (racine, dossier figures)
- Constantes physiques fondamentales (G, masse solaire, etc.)
- Conversions d'unites (UA, jour, annee)
- Conditions initiales J2000 des corps du systeme solaire
- Coefficients des integrateurs symplectiques (Ruth3, Yoshida4)
- Parametres de l'API NASA JPL Horizons
- Parametres du flyby de Jupiter
- Style des graphiques (couleurs, themes, DPI)
- Tolerances numeriques

Toutes les valeurs sont exprimees en unites SI (m, s, kg) sauf
indication contraire dans le nom de la variable.
"""

from pathlib import Path


# ============================================================
#  0. CHEMINS DU PROJET
# ============================================================

# Racine du projet (dossier contenant constantes.py)
RACINE_PROJET = Path(__file__).resolve().parent

# Dossier ou sont sauvegardees toutes les figures et animations generees
DOSSIER_FIGURES = RACINE_PROJET / "figures"

# Dossier ou sont sauvegardees les sorties tabulaires (CSV, JSON)
DOSSIER_DONNEES = RACINE_PROJET / "donnees"


# ============================================================
#  1. CONSTANTES PHYSIQUES FONDAMENTALES
# ============================================================

G = 6.67430e-11               # Constante gravitationnelle [m^3 kg^-1 s^-2]
GM_SOLEIL = 1.32712440018e20  # Parametre gravitationnel du Soleil [m^3 s^-2]


# ============================================================
#  2. CONVERSIONS D'UNITES
# ============================================================

UA = 1.495978707e11             # Unite astronomique [m]
JOUR = 24 * 3600                # 1 jour [s]
ANNEE = 365.25 * JOUR           # 1 annee julienne [s]
MASSE_SOLEIL = GM_SOLEIL / G    # Masse du Soleil [kg]


# ============================================================
#  3. SOUS-ENSEMBLE DE CORPS POUR LE SYSTEME REDUIT
# ============================================================

NOMS_CORPS_SYSTEME_REDUIT = {
    "Soleil", "Mercure", "Venus", "Terre",
    "Mars", "Jupiter", "Saturne", "Uranus", "Neptune",
}


# ============================================================
#  4. CONDITIONS INITIALES J2000
# ============================================================
#  Source : NASA JPL Horizons, epoque J2000 = JD 2451545.0 TDB
#  (2000-01-01 12:00:00 TDB), repere barycentrique du systeme
#  solaire, plan ecliptique J2000.
#  - position_ua : [UA]
#  - vitesse_ua_jour : [UA/jour]
# ============================================================

DONNEES_INITIALES_J2000 = [
    {
        "nom": "Soleil",
        "masse": MASSE_SOLEIL,
        "position_ua": [
            -7.137179161607904e-03,
            -2.795997495567612e-03,
            2.062985061910257e-04,
        ],
        "vitesse_ua_jour": [
            5.378460339618783e-06,
            -7.406916207973516e-06,
            -9.434293432137470e-08,
        ],
    },
    {
        "nom": "Mercure",
        "masse": 3.3011e23,
        "position_ua": [
            -1.372307845370601e-01,
            -4.500836156309240e-01,
            -2.439200845186075e-02,
        ],
        "vitesse_ua_jour": [
            2.137177412835578e-02,
            -6.455396660044872e-03,
            -2.487957757771483e-03,
        ],
    },
    {
        "nom": "Venus",
        "masse": 4.8675e24,
        "position_ua": [
            -7.254394755069969e-01,
            -3.545030569537367e-02,
            4.122048053303724e-02,
        ],
        "vitesse_ua_jour": [
            8.034959761149407e-04,
            -2.030262561844178e-02,
            -3.235458586621571e-04,
        ],
    },
    {
        "nom": "Terre",
        "masse": 5.97237e24,
        "position_ua": [
            -1.842722784343177e-01,
            9.644456892709630e-01,
            2.022132246085051e-04,
        ],
        "vitesse_ua_jour": [
            -1.720224660838933e-02,
            -3.166189060532839e-03,
            1.064592514002072e-08,
        ],
    },
    # La Lune est conservee comme corps independant pour mieux capter
    # la dynamique Terre-Lune dans le systeme barycentrique global.
    {
        "nom": "Lune",
        "masse": 7.342e22,
        "position_ua": [
            -1.862215600840044e-01,
            9.626075632308897e-01,
            4.446711984905560e-04,
        ],
        "vitesse_ua_jour": [
            -1.683057613107253e-02,
            -3.588367637063646e-03,
            -6.634893538849906e-06,
        ],
    },
    {
        "nom": "Mars",
        "masse": 6.4171e23,
        "position_ua": [
            1.383578742584744e00,
            -1.621231564658005e-02,
            -3.426136426962697e-02,
        ],
        "vitesse_ua_jour": [
            6.768779624069969e-04,
            1.517984117827960e-02,
            3.015574290837992e-04,
        ],
    },
    {
        "nom": "Ceres",
        "masse": 9.3835e20,
        "position_ua": [
            -2.386464885077254e00,
            7.926900413975719e-01,
            4.632118700964067e-01,
        ],
        "vitesse_ua_jour": [
            -3.578849812842602e-03,
            -1.059335553156894e-02,
            3.337592763237325e-04,
        ],
    },
    {
        "nom": "Vesta",
        "masse": 2.59076e20,
        "position_ua": [
            -1.360717616768760e00,
            -1.675932655357719e00,
            2.151081098783270e-01,
        ],
        "vitesse_ua_jour": [
            9.630182790454000e-03,
            -7.410142862651616e-03,
            -9.457992197256719e-04,
        ],
    },
    {
        "nom": "Pallas",
        "masse": 2.14e20,
        "position_ua": [
            -8.482756230018743e-01,
            1.650943429359446e00,
            -1.073683195989114e00,
        ],
        "vitesse_ua_jour": [
            -1.173215653440869e-02,
            -4.129381464666360e-03,
            3.817365987889363e-03,
        ],
    },
    {
        "nom": "Jupiter",
        "masse": 1.8982e27,
        "position_ua": [
            3.994040256427818e00,
            2.935779784974931e00,
            -1.015789849456240e-01,
        ],
        "vitesse_ua_jour": [
            -4.562948121087195e-03,
            6.435847855854325e-03,
            7.548691257292337e-05,
        ],
    },
    # Saturne est ajoutee comme corps perturbateur reel afin d'ameliorer
    # la fidelite dynamique a moyen et long terme du systeme.
    {
        "nom": "Saturne",
        "masse": 5.6834e26,
        "position_ua": [
            6.399273249217048e00,
            6.567192454614989e00,
            -3.688696745701767e-01,
        ],
        "vitesse_ua_jour": [
            -4.286506154280534e-03,
            3.883395100744251e-03,
            1.025581110922691e-04,
        ],
    },
    {
        "nom": "Uranus",
        "masse": 8.6810e25,
        "position_ua": [
            1.442471809676244e01,
            -1.373711939965492e01,
            -2.379354688209131e-01,
        ],
        "vitesse_ua_jour": [
            2.683627208509772e-03,
            2.665254700749824e-03,
            -2.488379610328529e-05,
        ],
    },
    {
        "nom": "Neptune",
        "masse": 1.02413e26,
        "position_ua": [
            1.680491007605190e01,
            -2.499455905985419e01,
            1.274288139389692e-01,
        ],
        "vitesse_ua_jour": [
            2.584290670584903e-03,
            1.769120292270417e-03,
            -9.611096855010698e-05,
        ],
    },
    {
        "nom": "Pluton",
        "masse": 1.303e22,
        "position_ua": [
            -9.882484437742571e00,
            -2.796158209495368e01,
            5.850660430638439e00,
        ],
        "vitesse_ua_jour": [
            3.043196189920157e-03,
            -1.541616015854067e-03,
            -7.223664535747650e-04,
        ],
    },
]


# ============================================================
#  5. COEFFICIENTS DES INTEGRATEURS SYMPLECTIQUES
# ============================================================

# Ruth (1983), ordre 3 — schema a 3 sous-pas drift-kick
COEFFS_RUTH3_C = [1.0, -2.0 / 3.0, 2.0 / 3.0]
COEFFS_RUTH3_D = [-1.0 / 24.0, 3.0 / 4.0, 7.0 / 24.0]

# Yoshida (1990), ordre 4 — composition de 3 pas de Verlet
_CBRT2 = 2.0 ** (1.0 / 3.0)
COEFF_YOSHIDA4_W1 = 1.0 / (2.0 - _CBRT2)        # ~  1.3512
COEFF_YOSHIDA4_W0 = -_CBRT2 / (2.0 - _CBRT2)    # ~ -1.7024


# ============================================================
#  6. PARAMETRES NASA JPL HORIZONS
# ============================================================

HORIZONS_URL = "https://ssd.jpl.nasa.gov/api/horizons.api"

# Date julienne de l'epoque J2000.0 TDB
JD_J2000 = 2451545.0

# Identifiants Horizons des corps du systeme solaire
HORIZONS_IDS = {
    "Mercure": "199",
    "Venus":   "299",
    "Terre":   "399",
    "Lune":    "301",
    "Mars":    "499",
    "Ceres":   "1;",
    "Pallas":  "2;",
    "Vesta":   "4;",
    "Jupiter": "599",
    "Saturne": "699",
    "Uranus":  "799",
    "Neptune": "899",
    "Pluton":  "999",
}

# Corps compares par defaut lors de la validation Horizons
# (tous les corps avec un ID Horizons, sauf le Soleil)
CORPS_VALIDATION_HORIZONS = [
    "Mercure", "Venus", "Terre", "Lune", "Mars",
    "Ceres", "Vesta", "Pallas",
    "Jupiter", "Saturne", "Uranus", "Neptune", "Pluton",
]


# Ordres theoriques attendus de chaque integrateur
ORDRES_THEORIQUES = {
    "Euler":    1,
    "Verlet":   2,
    "Ruth3":    3,
    "Yoshida4": 4,
    "RK4":      4,
}


# ============================================================
#  7. PARAMETRES DU FLYBY DE JUPITER
# ============================================================

MASSE_JUPITER       = 1.8982e27        # [kg]
MASSE_SONDE         = 1000.0           # [kg]
RAYON_DEPART_FLYBY  = 1.0 * UA         # Rayon de depart de la sonde [m]
RAYON_JUPITER_FLYBY = 5.203 * UA       # Rayon orbital de Jupiter [m]
FENETRE_FLYBY_JOURS = 180              # Demi-fenetre de mesure avant/apres [j]


# ============================================================
#  8. STYLE DES GRAPHIQUES
# ============================================================

DPI_EXPORT = 180

THEMES = {
    "light": {
        "figure_facecolor": "white",
        "axes_facecolor": "white",
        "text_color": "#111111",
        "grid_color": "#b8c2cc",
        "spine_color": "#666666",
        "legend_facecolor": "#f7f7f7",
        "legend_edgecolor": "#999999",
    },
    "dark": {
        "figure_facecolor": "#050816",
        "axes_facecolor": "#08101f",
        "text_color": "white",
        "grid_color": "#5d6d8a",
        "spine_color": "#aab6d0",
        "legend_facecolor": "#08101f",
        "legend_edgecolor": "#aab6d0",
    },
}

COULEURS_CORPS = {
    "Soleil": "gold",
    "Mercure": "lightgray",
    "Venus": "orange",
    "Terre": "deepskyblue",
    "Lune": "gainsboro",
    "Mars": "tomato",
    "Ceres": "yellowgreen",
    "Vesta": "lightcoral",
    "Pallas": "orchid",
    "Jupiter": "peru",
    "Saturne": "khaki",
    "Uranus": "mediumturquoise",
    "Neptune": "cornflowerblue",
    "Pluton": "violet",
    "Sonde": "white",
    "Asteroide": "cyan",
}

# Couleurs/marqueurs des integrateurs (utilises par les figures de validation)
COULEURS_INTEGRATEURS = {
    "Euler":    "tomato",
    "Verlet":   "deepskyblue",
    "Ruth3":    "mediumorchid",
    "Yoshida4": "limegreen",
    "RK4":      "orange",
}

MARQUEURS_INTEGRATEURS = {
    "Euler":    "v",
    "Verlet":   "o",
    "Ruth3":    "s",
    "Yoshida4": "D",
    "RK4":      "^",
}


# ============================================================
#  9. TOLERANCES NUMERIQUES
# ============================================================

# Seuil [m] sous lequel le Soleil est considere a l'origine
# (pour detecter le repere heliocentrique vs barycentrique)
SEUIL_REPERE_HELIOCENTRIQUE_M = 1e3

# Garde anti-arrondi sur la fin d'intervalle d'integration [s]
TOLERANCE_FIN_INTEGRATION_S = 1e-12
