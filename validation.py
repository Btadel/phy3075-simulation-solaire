import csv
import json
import time
import urllib.parse
import urllib.request
from copy import deepcopy

import numpy as np
import matplotlib.pyplot as plt

from constantes import (
    HORIZONS_URL,
    HORIZONS_IDS,
    JD_J2000,
    ORDRES_THEORIQUES,
    COULEURS_INTEGRATEURS,
    MARQUEURS_INTEGRATEURS,
)
from plot_style import appliquer_style_figure, sauvegarder_figure, styliser_axes, styliser_legende
from reference_frame import detect_frame, normaliser_pour_horizons

from simulation import (
    ANNEE,
    G,
    JOUR,
    MASSE_SOLEIL,
    UA,
    Corps,
    _trouver_corps,
    calculer_accelerations,
    calculer_energie,
    creer_systeme_solaire,
    verlet_vitesse,
    rk4_pas,
    euler_pas,
    ruth3_pas,
    yoshida4_pas,
    accelerations_depuis_positions,
)


def _creer_systeme_terre_soleil():
    """
    Cree un probleme a deux corps barycentrique a partir de l'etat
    Terre-Soleil de `simulation.py`.

    IMPORTANT : on utilise la position RELATIVE Terre-Soleil, pas la
    position barycentrique brute de la Terre (qui est relative au
    barycentre du systeme complet, pas du Soleil).
    """
    systeme = creer_systeme_solaire()
    terre_source = _trouver_corps(systeme, "Terre")
    soleil_source = _trouver_corps(systeme, "Soleil")

    masse_terre = terre_source.masse
    masse_totale = MASSE_SOLEIL + masse_terre

    # Position et vitesse relatives Terre-Soleil
    position_relative = terre_source.position - soleil_source.position
    vitesse_relative = terre_source.vitesse - soleil_source.vitesse

    # Reconstruction du systeme a deux corps dans le repere barycentrique
    position_soleil = -(masse_terre / masse_totale) * position_relative
    position_terre = (MASSE_SOLEIL / masse_totale) * position_relative
    vitesse_soleil = -(masse_terre / masse_totale) * vitesse_relative
    vitesse_terre = (MASSE_SOLEIL / masse_totale) * vitesse_relative

    return [
        Corps("Soleil", MASSE_SOLEIL, position_soleil, vitesse_soleil),
        Corps("Terre", masse_terre, position_terre, vitesse_terre),
    ]


def _position_relative_terre(corps_liste):
    soleil = _trouver_corps(corps_liste, "Soleil")
    terre = _trouver_corps(corps_liste, "Terre")
    return terre.position - soleil.position


def _vitesse_relative_terre(corps_liste):
    soleil = _trouver_corps(corps_liste, "Soleil")
    terre = _trouver_corps(corps_liste, "Terre")
    return terre.vitesse - soleil.vitesse


def _integrer_duree(corps_liste, integrateur_pas, duree_secondes, pas_temps):
    temps_courant = 0.0

    while temps_courant < duree_secondes - 1e-12:
        dt = min(pas_temps, duree_secondes - temps_courant)
        integrateur_pas(corps_liste, dt)
        temps_courant += dt

    return corps_liste


# -----------------------------------------------------------------------
#  Test de convergence
# -----------------------------------------------------------------------

def test_convergence():
    """
    Mesure l'erreur de position de la Terre apres 1 an pour plusieurs pas
    de temps et estime l'ordre de convergence par regression lineaire.
    """
    integrateurs = {
        "Euler": euler_pas,
        "Verlet": verlet_vitesse,
        "Ruth3": ruth3_pas,
        "Yoshida4": yoshida4_pas,
        "RK4": rk4_pas,
    }
    couleurs = COULEURS_INTEGRATEURS

    pas_jours = np.array([16.0, 8.0, 4.0, 2.0, 1.0, 0.5])
    pas_reference = 0.01 * JOUR
    duree_reference = ANNEE

    corps_reference = _creer_systeme_terre_soleil()
    _integrer_duree(corps_reference, rk4_pas, duree_reference, pas_reference)
    position_reference = _position_relative_terre(corps_reference)

    erreurs = {}
    ordres = {}

    figure, axes = plt.subplots(figsize=(8, 5))
    appliquer_style_figure(figure, theme="light")

    for nom, integrateur_pas in integrateurs.items():
        erreurs_nom = []

        for pas_jour in pas_jours:
            corps_liste = _creer_systeme_terre_soleil()
            _integrer_duree(corps_liste, integrateur_pas, ANNEE, pas_jour * JOUR)
            erreur = np.linalg.norm(_position_relative_terre(corps_liste) - position_reference)
            erreurs_nom.append(erreur)

        erreurs_nom = np.array(erreurs_nom)
        pente, _ = np.polyfit(np.log(pas_jours), np.log(np.maximum(erreurs_nom, 1e-30)), 1)

        erreurs[nom] = erreurs_nom
        ordres[nom] = pente

        axes.loglog(
            pas_jours,
            erreurs_nom,
            "o-",
            color=couleurs[nom],
            linewidth=1.5,
            label=f"{nom} (ordre ~ {pente:.2f})",
        )

    axes.set_xlabel("Pas de temps [jours]")
    axes.set_ylabel("Erreur de position [m]")
    axes.set_title("Convergence apres 1 an")
    styliser_axes(axes, theme="light")
    styliser_legende(axes.legend(), theme="light")
    figure.tight_layout()

    return {
        "pas_jours": pas_jours,
        "erreurs": erreurs,
        "ordres": ordres,
        "figure": figure,
        "axes": axes,
    }


# ---------------------------------------------------------------------------
# Validation against NASA JPL Horizons ephemeris
# ---------------------------------------------------------------------------

_HORIZONS_CACHE = {}


def _copier_resultat_horizons(resultat):
    copie = {}
    for cle, valeur in resultat.items():
        if isinstance(valeur, np.ndarray):
            copie[cle] = valeur.copy()
        elif isinstance(valeur, dict):
            copie[cle] = dict(valeur)
        else:
            copie[cle] = valeur
    return copie


def _extraire_vecteurs_horizons_csv(bloc):
    """
    Extrait X, Y, Z, VX, VY, VZ depuis le bloc $$SOE ... $$EOE de Horizons.
    """
    lignes = [ligne.strip() for ligne in bloc.splitlines() if ligne.strip()]

    for ligne in lignes:
        morceaux = [m.strip() for m in ligne.split(",")]

        if len(morceaux) < 8:
            continue

        try:
            x = float(morceaux[2].replace("D", "E"))
            y = float(morceaux[3].replace("D", "E"))
            z = float(morceaux[4].replace("D", "E"))
            vx = float(morceaux[5].replace("D", "E"))
            vy = float(morceaux[6].replace("D", "E"))
            vz = float(morceaux[7].replace("D", "E"))
            return np.array([x, y, z]), np.array([vx, vy, vz])
        except ValueError:
            continue

    raise ValueError(
        "Impossible d'extraire la ligne numerique Horizons. "
        f"Bloc recu :\n{bloc}"
    )


def requete_horizons_debug(corps_nom, epoch_jd, center="500@10"):
    """
    Interroge l'API NASA JPL Horizons et retourne les informations utiles
    au debug du parsing, des unites et du repere.
    """
    horizons_id = HORIZONS_IDS.get(corps_nom)
    if horizons_id is None:
        raise ValueError(f"Corps non pris en charge par Horizons : {corps_nom}")

    cle_cache = (corps_nom, round(float(epoch_jd), 12), center)
    if cle_cache in _HORIZONS_CACHE:
        return _copier_resultat_horizons(_HORIZONS_CACHE[cle_cache])

    params = {
        "format": "json",
        "COMMAND": horizons_id,
        "OBJ_DATA": "NO",
        "MAKE_EPHEM": "YES",
        "EPHEM_TYPE": "VECTORS",
        "CENTER": center,
        "TLIST": str(epoch_jd),
        "VEC_TABLE": "2",
        "REF_PLANE": "ECLIPTIC",
        "REF_SYSTEM": "J2000",
        "VEC_CORR": "NONE",
        "OUT_UNITS": "KM-S",
        "CSV_FORMAT": "YES",
        "VEC_LABELS": "NO",
    }

    url = HORIZONS_URL + "?" + urllib.parse.urlencode(params)

    with urllib.request.urlopen(url, timeout=30) as reponse:
        donnees = json.loads(reponse.read().decode("utf-8"))

    texte = donnees["result"]

    if "$$SOE" not in texte or "$$EOE" not in texte:
        raise ValueError(
            "Delimiteurs $$SOE/$$EOE introuvables dans la reponse Horizons.\n"
            f"Reponse recue :\n{texte[:1500]}"
        )

    debut = texte.index("$$SOE") + len("$$SOE")
    fin = texte.index("$$EOE")
    bloc = texte[debut:fin].strip()

    position_km, vitesse_km_s = _extraire_vecteurs_horizons_csv(bloc)
    position_m = position_km * 1e3
    vitesse_m_s = vitesse_km_s * 1e3

    resultat = {
        "url": url,
        "params": params,
        "epoch_jd": float(epoch_jd),
        "center": center,
        "ref_plane": params["REF_PLANE"],
        "ref_system": params["REF_SYSTEM"],
        "out_units": params["OUT_UNITS"],
        "raw_result": texte,
        "soe_block": bloc,
        "position_km": position_km,
        "vitesse_km_s": vitesse_km_s,
        "position_m": position_m,
        "vitesse_m_s": vitesse_m_s,
    }

    _HORIZONS_CACHE[cle_cache] = resultat
    return _copier_resultat_horizons(resultat)


def _requete_horizons(corps_nom, epoch_jd):
    """
    Interroge l'API NASA JPL Horizons et retourne
    (position_m, vitesse_ms) en 3D (x, y, z).
    """
    debug = requete_horizons_debug(corps_nom, epoch_jd, center="500@10")
    return debug["position_m"], debug["vitesse_m_s"]


def _calculer_stats_validation(valeurs):
    valeurs = np.asarray(valeurs, dtype=float)
    return {
        "moyenne": float(np.mean(valeurs)),
        "max": float(np.max(valeurs)),
        "finale": float(valeurs[-1]),
        "rms": float(np.sqrt(np.mean(valeurs ** 2))),
    }


def _calculer_validation_horizons(
    corps_noms=None,
    epoques_annees=None,
    pas_jours=1.0,
    mode_systeme="etendu",
    integrateur_pas=None,
    correction_terre_lune=True,
):
    """
    Calcule les erreurs de validation Horizons pour une configuration donnee.

    Parametres
    ----------
    integrateur_pas : callable ou None
        Fonction d'integration a utiliser. Par defaut : verlet_vitesse.
    correction_terre_lune : bool
        Si True et que la Lune est presente dans le systeme, la position
        de la Terre utilisee pour la comparaison avec Horizons est remplacee
        par le barycentre Terre-Lune (EMB). La simulation elle-meme n'est
        pas modifiee. Dans tous les cas, l'erreur brute (sans correction)
        est egalement calculee et retournee sous `erreurs_km_brutes`.
    """
    if corps_noms is None:
        corps_noms = ["Terre", "Mars", "Jupiter"]
    if epoques_annees is None:
        epoques_annees = [1.0, 2.0, 5.0, 10.0]
    if integrateur_pas is None:
        integrateur_pas = verlet_vitesse

    epoques_annees = sorted(epoques_annees)
    pas_temps = pas_jours * JOUR

    corps_liste = creer_systeme_solaire(mode=mode_systeme)
    erreurs_km = {nom: [] for nom in corps_noms}
    erreurs_relatives = {nom: [] for nom in corps_noms}
    # Erreurs sans correction Terre-Lune (egales a erreurs_km sauf pour la Terre
    # quand la Lune est presente et que `correction_terre_lune` est True).
    erreurs_km_brutes = {nom: [] for nom in corps_noms}
    erreurs_relatives_brutes = {nom: [] for nom in corps_noms}
    temps_ecoule_s = 0.0

    for t_annees in epoques_annees:
        restant = t_annees * ANNEE - temps_ecoule_s
        # 1e-6 s = 1 microseconde : garde anti-arrondi pour detecter la
        # fin de l'intervalle quand pas_temps ne divise pas exactement restant.
        while restant > 1e-6:
            dt = min(pas_temps, restant)
            integrateur_pas(corps_liste, dt)
            restant -= dt
        temps_ecoule_s = t_annees * ANNEE

        epoch_jd = JD_J2000 + temps_ecoule_s / JOUR
        corps_test = normaliser_pour_horizons(deepcopy(corps_liste))
        corps_map = {corps.nom: corps for corps in corps_test}

        # Barycentre Terre-Lune : utilise a la place de la Terre seule pour
        # la comparaison. L'oscillation Terre<->EMB (amplitude ~4700 km,
        # periode ~27 j) domine l'erreur quand dt = 1 j ne resout pas le
        # mois lunaire. Remplacer la Terre par EMB supprime ce bruit de
        # periode courte et revele l'erreur dynamique de l'integrateur.
        position_emb = None
        if correction_terre_lune and "Terre" in corps_map and "Lune" in corps_map:
            terre_corps = corps_map["Terre"]
            lune_corps = corps_map["Lune"]
            masse_totale_em = terre_corps.masse + lune_corps.masse
            position_emb = (
                terre_corps.masse * np.asarray(terre_corps.position, dtype=float)
                + lune_corps.masse * np.asarray(lune_corps.position, dtype=float)
            ) / masse_totale_em

        for nom in corps_noms:
            if nom not in corps_map:
                raise ValueError(
                    f"Le corps {nom!r} n'est pas present dans le systeme {mode_systeme!r}."
                )

            pos_sim_brute = np.asarray(corps_map[nom].position, dtype=float)
            pos_hor, _ = _requete_horizons(nom, epoch_jd)
            pos_hor = np.asarray(pos_hor, dtype=float)

            if pos_sim_brute.shape == (2,):
                pos_sim_brute = np.append(pos_sim_brute, 0.0)
            if pos_hor.shape == (2,):
                pos_hor = np.append(pos_hor, 0.0)

            # Position utilisee pour la comparaison effective : EMB pour la
            # Terre si disponible, sinon la position simulee brute.
            if nom == "Terre" and position_emb is not None:
                pos_sim_compare = position_emb
            else:
                pos_sim_compare = pos_sim_brute

            distance_reference_km = np.linalg.norm(pos_hor) / 1e3

            erreur_km_corrigee = np.linalg.norm(pos_sim_compare - pos_hor) / 1e3
            erreur_rel_corrigee = (
                erreur_km_corrigee / distance_reference_km if distance_reference_km > 0 else 0.0
            )

            erreur_km_brute = np.linalg.norm(pos_sim_brute - pos_hor) / 1e3
            erreur_rel_brute = (
                erreur_km_brute / distance_reference_km if distance_reference_km > 0 else 0.0
            )

            erreurs_km[nom].append(float(erreur_km_corrigee))
            erreurs_relatives[nom].append(float(erreur_rel_corrigee))
            erreurs_km_brutes[nom].append(float(erreur_km_brute))
            erreurs_relatives_brutes[nom].append(float(erreur_rel_brute))

    stats_km = {nom: _calculer_stats_validation(erreurs_km[nom]) for nom in corps_noms}
    stats_relatives = {nom: _calculer_stats_validation(erreurs_relatives[nom]) for nom in corps_noms}
    stats_km_brutes = {nom: _calculer_stats_validation(erreurs_km_brutes[nom]) for nom in corps_noms}

    return {
        "corps_noms": list(corps_noms),
        "epoques_annees": list(epoques_annees),
        "pas_jours": float(pas_jours),
        "mode_systeme": mode_systeme,
        "correction_terre_lune": bool(correction_terre_lune),
        "erreurs_km": erreurs_km,
        "erreurs_relatives": erreurs_relatives,
        "erreurs_km_brutes": erreurs_km_brutes,
        "erreurs_relatives_brutes": erreurs_relatives_brutes,
        "stats_km": stats_km,
        "stats_relatives": stats_relatives,
        "stats_km_brutes": stats_km_brutes,
    }


# -----------------------------------------------------------------------
#  Comparaison complete des 5 integrateurs vs Horizons
# -----------------------------------------------------------------------
#  Meme systeme, meme duree, meme pas de temps pour les 5 integrateurs.
#  Produit un tableau console et un graphe en deux panneaux :
#    - erreur de position (Terre) vs Horizons en fonction du temps
#    - derive relative de l'energie totale |(E - E0) / E0|
# -----------------------------------------------------------------------

def _exporter_resultats_csv(
    resultats,
    corps_noms,
    epoques_annees,
    duree_annees,
    pas_jours,
    mode_systeme,
):
    """
    Exporte les resultats de la comparaison Horizons dans deux fichiers CSV :
    - comparaison_erreurs.csv  : une ligne par (integrateur, corps, epoque)
    - comparaison_synthese.csv : une ligne par integrateur (temps + derive E)

    Les fichiers sont sauvegardes dans le dossier `donnees/`.
    """
    from constantes import DOSSIER_DONNEES
    DOSSIER_DONNEES.mkdir(parents=True, exist_ok=True)

    chemin_erreurs = DOSSIER_DONNEES / "comparaison_erreurs.csv"
    with open(chemin_erreurs, "w", newline="", encoding="utf-8") as fichier:
        ecrivain = csv.writer(fichier)
        ecrivain.writerow([
            "integrateur",
            "ordre_theorique",
            "corps",
            "epoque_annees",
            "erreur_km",
            "duree_simulation_annees",
            "pas_jours",
            "mode_systeme",
        ])
        for nom_integ, donnees in resultats.items():
            ordre = donnees["ordre"]
            for corps in corps_noms:
                if corps not in donnees["erreurs_km"]:
                    continue
                erreurs = donnees["erreurs_km"][corps]
                for t_an, err in zip(epoques_annees, erreurs):
                    ecrivain.writerow([
                        nom_integ,
                        f"{ordre:.1f}",
                        corps,
                        f"{t_an:g}",
                        f"{err:.6e}",
                        f"{duree_annees:g}",
                        f"{pas_jours:g}",
                        mode_systeme,
                    ])

    chemin_synthese = DOSSIER_DONNEES / "comparaison_synthese.csv"
    with open(chemin_synthese, "w", newline="", encoding="utf-8") as fichier:
        ecrivain = csv.writer(fichier)
        ecrivain.writerow([
            "integrateur",
            "ordre_theorique",
            "duree_calcul_s",
            "derive_energie_finale",
            "energie_initiale_J",
        ])
        for nom_integ, donnees in resultats.items():
            ecrivain.writerow([
                nom_integ,
                f"{donnees['ordre']:.1f}",
                f"{donnees['duree_calcul']:.4f}",
                f"{donnees['derive_energie_finale']:+.4e}",
                f"{donnees['energie_initiale']:.6e}",
            ])

    print(f"  Resultats detailles sauvegardes : {chemin_erreurs}")
    print(f"  Synthese sauvegardee            : {chemin_synthese}")


def comparer_tous_integrateurs_horizons(
    corps_noms=None,
    duree_annees=10.0,
    pas_jours=0.1,
    epoques_annees=(1.0, 2.0, 5.0, 10.0),
    mode_systeme="etendu",
    mesurer_ordres=False,
    echantillonnage_energie=10,
):
    """
    Compare les 5 integrateurs (Euler, Verlet, RK4, Ruth3, Yoshida4) contre
    NASA JPL Horizons sur un meme systeme de reference.

    Pour chaque integrateur, on relance la simulation depuis J2000 avec les
    memes conditions initiales, le meme pas de temps et la meme duree, puis
    on compare les positions simulees aux ephemerides Horizons aux epoques
    demandees. Par defaut, tous les corps de `CORPS_VALIDATION_HORIZONS`
    sont compares. On mesure aussi la derive relative de l'energie totale.
    """
    from constantes import CORPS_VALIDATION_HORIZONS
    if corps_noms is None:
        corps_noms = list(CORPS_VALIDATION_HORIZONS)
    else:
        corps_noms = list(corps_noms)
    epoques_annees = sorted(float(epoque) for epoque in epoques_annees)
    pas_temps = pas_jours * JOUR

    integrateurs = {
        "Euler": euler_pas,
        "Verlet": verlet_vitesse,
        "Ruth3": ruth3_pas,
        "Yoshida4": yoshida4_pas,
        "RK4": rk4_pas,
    }
    couleurs = COULEURS_INTEGRATEURS
    marqueurs = MARQUEURS_INTEGRATEURS

    ordres = dict(ORDRES_THEORIQUES)
    if mesurer_ordres:
        print("Mesure des ordres de convergence via test_convergence() ...")
        resultat_conv = test_convergence()
        plt.close(resultat_conv["figure"])
        for nom_integ, ordre_mesure in resultat_conv["ordres"].items():
            ordres[nom_integ] = abs(float(ordre_mesure))

    resultats = {}

    for nom_integ, fonction_integ in integrateurs.items():
        print(f"  Simulation avec {nom_integ} ({duree_annees:g} ans, dt = {pas_jours:g} j) ...")
        corps_liste = creer_systeme_solaire(mode=mode_systeme)
        energie_initiale = calculer_energie(corps_liste)

        temps_energies = [0.0]
        derives_energie = [0.0]
        erreurs_par_corps = {nom: [] for nom in corps_noms}

        temps_courant = 0.0
        etape = 0
        duree_calcul = 0.0  # cumul du temps CPU passe dans l'integration seule

        # On integre par segments successifs : au bout de chaque epoque cible
        # on fige la position et on interroge Horizons pour cette date.
        for t_cible_annees in epoques_annees:
            t_cible_s = t_cible_annees * ANNEE

            # Chronometre ouvert : on mesure seulement l'integration numerique
            # (appels a fonction_integ + bilans d'energie), pas le snapshot
            # ni la requete Horizons qui vient apres.
            debut = time.perf_counter()
            while temps_courant < t_cible_s - 1e-6:
                dt = min(pas_temps, t_cible_s - temps_courant)
                fonction_integ(corps_liste, dt)
                temps_courant += dt
                etape += 1
                if etape % echantillonnage_energie == 0:
                    energie_courante = calculer_energie(corps_liste)
                    temps_energies.append(temps_courant / ANNEE)
                    derives_energie.append(
                        (energie_courante - energie_initiale) / abs(energie_initiale)
                    )
            fin = time.perf_counter()
            duree_calcul += fin - debut

            # Snapshot pour la comparaison Horizons a t = t_cible.
            # Le cache _HORIZONS_CACHE evite les appels reseau redondants
            # quand plusieurs integrateurs demandent la meme epoque.
            epoch_jd = JD_J2000 + temps_courant / JOUR
            corps_test = normaliser_pour_horizons(deepcopy(corps_liste))
            corps_map = {corps.nom: corps for corps in corps_test}

            for nom in corps_noms:
                if nom not in corps_map:
                    raise ValueError(
                        f"Le corps {nom!r} n'est pas present dans le systeme {mode_systeme!r}."
                    )
                position_simulee = np.asarray(corps_map[nom].position, dtype=float)
                position_horizons, _ = _requete_horizons(nom, epoch_jd)
                position_horizons = np.asarray(position_horizons, dtype=float)
                erreur_km = np.linalg.norm(position_simulee - position_horizons) / 1e3
                erreurs_par_corps[nom].append(float(erreur_km))

        # Echantillon final d'energie si la derniere etape n'a pas ete enregistree.
        if temps_energies[-1] < temps_courant / ANNEE - 1e-9:
            energie_finale = calculer_energie(corps_liste)
            temps_energies.append(temps_courant / ANNEE)
            derives_energie.append(
                (energie_finale - energie_initiale) / abs(energie_initiale)
            )

        derive_finale = float(derives_energie[-1])

        resultats[nom_integ] = {
            "ordre": ordres[nom_integ],
            "erreurs_km": erreurs_par_corps,
            "temps_energies": np.array(temps_energies),
            "derives_energie": np.array(derives_energie),
            "derive_energie_finale": derive_finale,
            "energie_initiale": energie_initiale,
            "duree_calcul": duree_calcul,
        }

    # -------------------------------------------------------------------
    #  Tableau console
    # -------------------------------------------------------------------
    colonnes_epoques_terre = [t for t in (1.0, 5.0, 10.0) if t in epoques_annees]
    t_jupiter = max(epoques_annees)

    entete = (
        f"{'Integrateur':<12} | {'Ordre':>5} | "
        + " | ".join(f"{'Terre ' + format(t, 'g') + 'an':>12}" for t in colonnes_epoques_terre)
        + f" | {'Jupiter ' + format(t_jupiter, 'g') + 'an':>14} | {'dE/E0':>10}"
        + f" | {'Temps (s)':>9}"
    )
    separateur = "-" * len(entete)

    print()
    print(f"Comparaison des integrateurs vs Horizons "
          f"(mode {mode_systeme}, dt = {pas_jours:g} j, duree = {duree_annees:g} ans) :")
    print(entete)
    print(separateur)

    for nom_integ in integrateurs:
        donnees = resultats[nom_integ]
        ligne = f"{nom_integ:<12} | {donnees['ordre']:>5.2f} | "
        for t in colonnes_epoques_terre:
            index = epoques_annees.index(t)
            erreur_terre = donnees["erreurs_km"]["Terre"][index]
            ligne += f"{erreur_terre:>10,.0f} km | "
        index_jupiter = epoques_annees.index(t_jupiter)
        erreur_jupiter = donnees["erreurs_km"]["Jupiter"][index_jupiter]
        ligne += f"{erreur_jupiter:>12,.0f} km | "
        ligne += f"{donnees['derive_energie_finale']:>+10.2e}"
        ligne += f" | {donnees['duree_calcul']:>7.2f} s"
        print(ligne)

    # Resume de performance : integrateur le plus rapide et ratio lent/rapide.
    durees = {nom: resultats[nom]["duree_calcul"] for nom in integrateurs}
    nom_plus_rapide = min(durees, key=durees.get)
    nom_plus_lent = max(durees, key=durees.get)
    duree_min = durees[nom_plus_rapide]
    duree_max = durees[nom_plus_lent]
    ratio = duree_max / duree_min if duree_min > 0.0 else float("inf")
    print(
        f"Integrateur le plus rapide : {nom_plus_rapide}  |  "
        f"Ratio lent/rapide : {ratio:.1f}x  "
        f"({nom_plus_lent} / {nom_plus_rapide})"
    )

    # -------------------------------------------------------------------
    #  Graphe a deux panneaux
    # -------------------------------------------------------------------
    figure, (axe_gauche, axe_droite) = plt.subplots(1, 2, figsize=(14, 5.5))
    appliquer_style_figure(figure, theme="light")

    for nom_integ in integrateurs:
        donnees = resultats[nom_integ]

        # Panneau gauche : erreur de position Terre en log-log
        axe_gauche.plot(
            epoques_annees,
            donnees["erreurs_km"]["Terre"],
            marker=marqueurs[nom_integ],
            color=couleurs[nom_integ],
            linewidth=1.8,
            markersize=7,
            label=f"{nom_integ} (ordre {donnees['ordre']:.1f})",
        )

        # Panneau droit : |(E - E0) / E0| en log, clippe a un plancher
        # numerique pour eviter log(0) si l'energie est parfaitement conservee
        # a l'iteration 0.
        derives_abs = np.abs(donnees["derives_energie"])
        derives_abs = np.where(derives_abs > 1e-18, derives_abs, 1e-18)
        axe_droite.plot(
            donnees["temps_energies"],
            derives_abs,
            color=couleurs[nom_integ],
            linewidth=1.4,
            label=nom_integ,
        )

    axe_gauche.set_xscale("log")
    axe_gauche.set_yscale("log")
    axe_gauche.set_xlabel("Temps depuis J2000 [annees]")
    axe_gauche.set_ylabel("Erreur de position Terre [km]")
    axe_gauche.set_title("Erreur Terre vs Horizons")
    styliser_axes(axe_gauche, theme="light")
    styliser_legende(axe_gauche.legend(loc="upper left"), theme="light")

    axe_droite.set_yscale("log")
    axe_droite.set_xlabel("Temps [annees]")
    axe_droite.set_ylabel("|(E - E0) / E0|")
    axe_droite.set_title("Derive d'energie totale")
    styliser_axes(axe_droite, theme="light")
    styliser_legende(axe_droite.legend(loc="lower right"), theme="light")

    figure.suptitle(
        f"Comparaison des integrateurs — Terre, {duree_annees:g} ans",
        fontsize=14,
        y=0.99,
    )
    figure.tight_layout(rect=(0, 0, 1, 0.95))
    sauvegarder_figure(figure, "comparaison_integrateurs_horizons.png", theme="light")

    # -------------------------------------------------------------------
    #  Barplot horizontal : temps de calcul par integrateur
    # -------------------------------------------------------------------
    #  Rouge = Euler (ordre 1, non symplectique).
    #  Vert = integrateurs symplectiques (Verlet, Ruth3, Yoshida4).
    #  Jaune = RK4 (ordre 4, non symplectique).
    couleurs_temps = {
        "Euler": "tomato",
        "Verlet": "mediumseagreen",
        "Ruth3": "seagreen",
        "Yoshida4": "limegreen",
        "RK4": "gold",
    }
    noms_liste = list(integrateurs.keys())
    durees_liste = [resultats[nom]["duree_calcul"] for nom in noms_liste]
    couleurs_liste = [couleurs_temps[nom] for nom in noms_liste]

    figure_temps, axe_temps = plt.subplots(figsize=(8, 4.5))
    appliquer_style_figure(figure_temps, theme="light")
    barres = axe_temps.barh(noms_liste, durees_liste, color=couleurs_liste, edgecolor="black")
    for barre, duree in zip(barres, durees_liste):
        axe_temps.text(
            duree, barre.get_y() + barre.get_height() / 2,
            f" {duree:.2f} s",
            va="center", ha="left", fontsize=9,
        )
    axe_temps.invert_yaxis()  # Euler en haut, RK4 en bas
    axe_temps.set_xlabel("Temps de calcul [s]")
    axe_temps.set_title(
        f"Temps de calcul par integrateur ({duree_annees:g} ans, dt = {pas_jours:g} j)"
    )
    styliser_axes(axe_temps, theme="light")
    figure_temps.tight_layout()
    sauvegarder_figure(figure_temps, "benchmark_temps.png", theme="light")

    # Export CSV des resultats detailles
    _exporter_resultats_csv(
        resultats=resultats,
        corps_noms=corps_noms,
        epoques_annees=epoques_annees,
        duree_annees=duree_annees,
        pas_jours=pas_jours,
        mode_systeme=mode_systeme,
    )

    return {
        "integrateurs": list(integrateurs.keys()),
        "corps_noms": corps_noms,
        "epoques_annees": list(epoques_annees),
        "pas_jours": float(pas_jours),
        "duree_annees": float(duree_annees),
        "mode_systeme": mode_systeme,
        "ordres": ordres,
        "resultats": resultats,
        "figure": figure,
        "figure_temps": figure_temps,
    }

