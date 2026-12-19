# Réseaux biologiques en Python

Ce projet a été réalisé dans le cadre de l'UE Gestion de projet. Il développe en Python des outils pour lire, explorer et analyser des graphes d'interactions protéine-protéine, d'après le sujet « Projet Réseaux Biologiques en Python » d'Emmanuelle Becker.

Notre équipe est composée de cinq personnes : BRUGEL Théo - DULONG Matys - PERROT Corentin - SACILE Yannis - NDJABENGUE David.

| Membre           | Rôle                                     |
| ---------------- | ---------------------------------------- |
| NDJABENGUE David | Chef de projet, développeur              |
| BRUGEL Théo      | Responsable des commits git, développeur |
| DULONG Matys     | Développeur                              |
| PERROT Corentin  | Développeur                              |
| SACILE Yannis    | Développeur                              |

Cliente : Emmanuelle Becker.
Encadrante : Annabelle Monnier.

## Organisation du dépôt

```
data/        fichiers d'interactions (toy_example.txt, Human_HighQuality.txt)
scripts/     read_graph.py (chapitre 1), interactome.py (classe Interactome, chapitres 1 à 5), demo_er.py
tests/       tests unitaires pytest, un fichier par chapitre
```

## Utilisation

Dépendances : Python 3, `numpy`, `pytest`.

```bash
pip install numpy pytest
pytest -v                    # lance tous les tests depuis la racine
python3 scripts/demo_er.py   # démonstration de la question 4.1.2
```

## Contenu par chapitre

| Chapitre                | Méthodes de `Interactome`                                                                                                                  |
| ----------------------- | ------------------------------------------------------------------------------------------------------------------------------------------ |
| 1. Lecture              | `read_interaction_file_dict`, `_list`, `_mat`, `read_interaction_file`, `is_interaction_file`                                              |
| 2. Exploration          | `count_vertices`, `count_edges`, `clean_interactome`, `get_degree`, `get_max_degree`, `get_ave_degree`, `count_degree`, `histogram_degree` |
| 3. Objet                | constructeur, `density`, `clustering`                                                                                                      |
| 4. Graphes aléatoires   | `graph_er`, `graphba`                                                                                                                      |
| 5. Composantes connexes | `count_CC`, `write_CC`, `extract_CC`, `compute_CC`                                                                                         |

## Réponses aux questions

Les chiffres sont obtenus sur `Human_HighQuality.txt` (9 596 protéines, 27 276 interactions).

**1.2.5 - Gros graphes.** Lire le fichier une seule fois et ne pas afficher les structures pendant la lecture comme on le fait mais surtout éviter la matrice dense car elle croît en n² et occupe 737 Mo pour seulement 27 276 interactions. Un type plus petit (`np.int8`) ou une matrice creuse (`scipy.sparse`) peut la réduit fortement.

**2.2.5 - Distribution des degrés.** Elle est asymétrique en effet 3 219 protéines n'ont qu'un partenaire et 61,8 % en ont au plus 3, alors que 23 _hubs_ en ont plus de 100 (jusqu'à 207). Le réseau est sans échelle donc robuste à la perte d'une protéine prise au hasard mais fragile si l'on touche aux hubs.

**3.1.1 - Lectures du fichier.** Au chapitre 2, `histogram_degree(file, dmin, dmax)` relisait le fichier à chaque appel, et une fois par degré si elle appelait `count_degree`. Avec la classe, le fichier est lu à la construction de l'objet, puis `histogram_degree` travaille sur l'attribut `int_dict` sans le relire.

**4.1.2 - Erdös-Rényi.** Pour p = 0,3 et n = 1 000, les degrés suivent une loi binomiale centrée sur 0,3 × 999 ≈ 300. À densité égale au réseau humain, le degré maximal n'est que de 18 donc ce modèle ne produit pas de hubs.

**4.2.2 - Barabási-Albert.** Pour m = 3 et n = 9 596, 40 % des sommets ont le degré minimal 3 et quelques hubs dépassent 300 cela montre que l'attachement préférentiel reproduit la distribution sans échelle du réseau réel.

**5.1.1 - Composante connexe.** C'est un sous-graphe connexe maximal car deux protéines de la composante sont toujours reliées par un chemin, et aucune autre ne peut y être ajoutée. Le réseau humain en compte 139, dont une composante géante de 9 252 protéines (96,4 %).
