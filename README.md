# Simulation N-corps du système solaire

Projet final du cours PHY3075 (Université de Montréal, hiver 2026).

Le projet simule en Python la dynamique gravitationnelle du système solaire et compare la simulation aux éphémérides de la NASA (JPL Horizons). Il a trois volets :

- **Orbites planétaires** simulées à partir des conditions initiales J2000, puis validées avec Horizons
- **Comparaison de 5 intégrateurs numériques** (Euler, Verlet vitesse, Ruth 3, Yoshida 4, RK4), en regardant la conservation de l'énergie et l'ordre de convergence
- **Chaos orbital** : sections de Poincaré et sensibilité aux conditions initiales

![Comparaison des intégrateurs](figures/comparaison_integrateurs_horizons.png)

## Résultats principaux

- Avec Verlet vitesse, la dérive relative de l'énergie reste autour de **1e-8 sur 20 ans**. Verlet est symplectique, ce qui le rend adapté aux temps longs. RK4 est plus précis à court terme, mais son énergie dérive lentement.
- Les ordres de convergence mesurés correspondent à la théorie : Euler ~1, Verlet ~2, Ruth3 ~3, Yoshida4 et RK4 ~4.
- La période simulée de la Terre est de 365,49 jours, pour 365,25 jours en réalité.
- Le flyby de Jupiter calcule le gain de vitesse d'une sonde par assistance gravitationnelle :

![Flyby de Jupiter](figures/orbites.png)

## Installation

```bash
git clone https://github.com/Btadel/phy3075-simulation-solaire.git
cd phy3075-simulation-solaire
pip install -r requirements.txt
```

## Utilisation

```bash
python main.py        # menu interactif
python main.py 3      # lance directement une option
```

| Option | Analyse |
| --- | --- |
| 1 | Orbites du système solaire (10 ans) |
| 2 | Flyby de Jupiter (sonde spatiale) |
| 3 | Comparaison des 5 intégrateurs avec Horizons |
| 4 | Test de convergence en pas de temps |
| 5 | Étude de stabilité (chaos) |
| 6 | Sensibilité aux conditions initiales |
| 0 | Tout lancer |

L'option 3 interroge l'API Horizons, donc il faut une connexion internet.

Utilisation dans un script :

```python
from simulation import creer_systeme_solaire, simuler, tracer_orbites

corps = creer_systeme_solaire()
simuler(corps, duree_annees=10, pas_jours=1, integrateur="verlet")
tracer_orbites(corps, "Orbites du système solaire")
```

Intégrateurs disponibles : `verlet` (par défaut), `rk4`, `ruth3`, `yoshida4`, `euler`.

## Structure

| Fichier | Rôle |
| --- | --- |
| `simulation.py` | Simulation principale : forces, intégrateurs, orbites, énergie, animation, flyby |
| `validation.py` | Comparaison des intégrateurs, tests de convergence, comparaison avec Horizons |
| `reference_frame.py` | Changements de référentiel (barycentrique / héliocentrique) |
| `constantes.py` | Constantes physiques et conditions initiales J2000 |
| `plot_style.py` | Mise en forme des graphiques |
| `main.py` | Menu qui lance les analyses |
| `figures/`, `donnees/` | Figures et résultats exportés |

## Notes sur la physique

- Les conditions initiales viennent de NASA JPL Horizons à l'époque J2000, dans le repère barycentrique. Le code travaille en unités SI (m, m/s).
- Le calcul des forces est en O(N²), avec la forme vectorielle G·m·r/|r|³.
- Un pas de 1 jour est un bon compromis entre précision et temps de calcul. Pour les sections de Poincaré, il faut simuler longtemps (environ 200 ans) pour avoir assez de points.

---

Adel Boudia, cours de Normand Mousseau
