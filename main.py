"""Point d'entree unique du projet PHY3075."""
import sys

MENU = """
╔══════════════════════════════════════════════════════╗
║            Systeme Solaire — Menu principal          ║
╠══════════════════════════════════════════════════════╣
║   1. Orbites du systeme solaire (10 ans)             ║
║   2. Flyby de Jupiter (sonde spatiale)               ║
║   3. Comparaison des 5 integrateurs vs Horizons      ║
║   4. Test de convergence en pas de temps             ║
║   5. Etude de stabilite (chaos)                      ║
║   6. Sensibilite aux conditions initiales            ║
╠══════════════════════════════════════════════════════╣
║   0. Tout lancer                                     ║
║   q. Quitter                                         ║
╚══════════════════════════════════════════════════════╝
"""


def lancer_orbites():
    from simulation import creer_systeme_solaire, simuler, tracer_orbites
    import matplotlib.pyplot as plt
    print("Simulation du systeme solaire sur 10 ans...")
    corps = creer_systeme_solaire(mode="etendu")
    simuler(corps, duree_annees=10, pas_jours=1.0)
    tracer_orbites(corps, titre="Systeme solaire — 10 ans")
    plt.show()


def lancer_flyby():
    from simulation import simuler_flyby_jupiter
    import matplotlib.pyplot as plt
    print("Simulation du flyby de Jupiter...")
    simuler_flyby_jupiter()
    plt.show()


def lancer_integrateurs():
    from validation import comparer_tous_integrateurs_horizons
    import matplotlib.pyplot as plt
    print("Comparaison des 5 integrateurs vs NASA Horizons (reseau requis)...")
    comparer_tous_integrateurs_horizons()
    plt.show()


def lancer_convergence():
    from validation import test_convergence
    import matplotlib.pyplot as plt
    print("Test de convergence...")
    test_convergence()
    plt.show()


def lancer_stabilite():
    from chaos_poincare import etude_stabilite
    import matplotlib.pyplot as plt
    print("Etude de stabilite des asteroides...")
    etude_stabilite()
    plt.show()


def lancer_sensibilite():
    from chaos_poincare import sensibilite_conditions_initiales
    import matplotlib.pyplot as plt
    print("Sensibilite aux conditions initiales...")
    sensibilite_conditions_initiales(rayon_UA=3.2)
    plt.show()


ACTIONS = {
    "1": ("Orbites du systeme solaire",         lancer_orbites),
    "2": ("Flyby de Jupiter",                    lancer_flyby),
    "3": ("Comparaison des integrateurs",        lancer_integrateurs),
    "4": ("Test de convergence",                 lancer_convergence),
    "5": ("Etude de stabilite",                  lancer_stabilite),
    "6": ("Sensibilite aux conditions initiales", lancer_sensibilite),
}

TOUT = ["1", "2", "3", "4", "5", "6"]


def main():
    if len(sys.argv) > 1:
        choix_list = sys.argv[1:]
    else:
        print(MENU)
        entree = input("Ton choix : ").strip().lower()
        choix_list = ["0"] if entree == "0" else [entree]

    for choix in choix_list:
        if choix == "q":
            break
        if choix == "0":
            for cle in TOUT:
                nom, fn = ACTIONS[cle]
                print(f"\n{'='*54}\n  {nom}\n{'='*54}")
                try:
                    fn()
                except Exception as e:
                    print(f"  [ERREUR] {e}")
        elif choix in ACTIONS:
            nom, fn = ACTIONS[choix]
            print(f"\n{nom}")
            fn()
        else:
            print(f"Choix invalide : {choix!r}")


if __name__ == "__main__":
    main()
