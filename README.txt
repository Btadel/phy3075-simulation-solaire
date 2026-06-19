Projet final PHY3075 - Simulation N-corps du systeme solaire
Adel Boudia
Universite de Montreal, hiver 2026 (cours de Normand Mousseau)

Le but du projet est de simuler la dynamique gravitationnelle du systeme
solaire en Python. Il y a trois volets :
- simulation des orbites planetaires et validation avec les donnees NASA Horizons
- comparaison de plusieurs integrateurs numeriques (conservation de l'energie, ordre de convergence)
- une etude qualitative du chaos orbital avec des sections de Poincare

Contenu des fichiers :

simulation.py       simulation principale (orbites, energie, animation, flyby de Jupiter)
validation.py       comparaison des integrateurs, tests de convergence, comparaison avec Horizons
reference_frame.py  changements de referentiel (barycentrique / heliocentrique)
plot_style.py       mise en forme des graphiques
constantes.py       constantes physiques et conditions initiales J2000
main.py             menu interactif qui lance toutes les analyses

Dependances : numpy, matplotlib, pillow, astropy
(pip install numpy matplotlib pillow astropy)

Pour lancer le projet :

    python main.py

Un menu s'affiche avec toutes les options (orbites, animation, flyby,
comparaison des integrateurs, validation Horizons, etc). On peut aussi
lancer une option directement, par exemple python main.py 7.

Exemple d'utilisation dans un script :

    from simulation import creer_systeme_solaire, simuler, tracer_orbites
    corps = creer_systeme_solaire()
    simuler(corps, duree_annees=10, pas_jours=1, integrateur="verlet")
    tracer_orbites(corps, "Orbites du systeme solaire")

Quelques notes sur la physique :

On utilise Verlet vitesse comme integrateur principal parce qu'il est
symplectique, donc il conserve bien l'energie sur des temps longs. RK4 est
plus precis a court terme mais son energie derive lentement, ce qui n'est
pas physique pour des orbites. Sur 20 ans la derive relative d'energie avec
Verlet est d'environ 1e-8.

Les conditions initiales viennent de NASA JPL Horizons a l'epoque J2000,
en repere barycentrique. En interne tout est en metres et m/s.

Un pas de 1 jour est un bon compromis precision/vitesse. Pour les sections
de Poincare il faut des simulations longues (environ 200 ans) sinon on n'a
pas assez de points.
