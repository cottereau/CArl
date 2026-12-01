# CArl — Time_PH partitionné en vitesse

## Objet de cette version

Time_PH autonome : assemblage direct des matrices effectives, sans paramètres temporels de référence et sans dépendance aux résultats Time_Mono. L'application temporelle Time_Mono a été supprimée ; PH à m=1 fournit le cas mono-pas. Les opérations FETI d'origine restent inchangées. Le solveur linéaire historique est générique et indépendant de toute intégration temporelle. L'algorithme PH utilise le multiplicateur précédent pour le prédicteur micro, puis des réponses liées en rampe et une résolution FETI terminale implicite.

Code de production : C++11, libMesh, MPI, PETSc, GetPot, PerfLog, CMake et Bash. Les rôles temporels sont distincts des poids Arlequin spatiaux.

**Statut : à compiler et valider avec les vraies bibliothèques du projet.** Les contrôles de setup et de scripts ont été exécutés avec des remplacements minimaux de GetPot/libMesh et des exécutables d'assemblage factices. Ils ne valident pas les nouveaux assemblages mécaniques réels.

## 1. Lancement depuis Cpp/bin

```bash
cmake ..
make -j2
ln -s ../examples/scripts scripts # seulement si scripts est absent
```

### Exécutables historiques réutilisés

Les noms historiques sont réutilisés. Le driver ajoute `--time-ph` uniquement aux assembleurs d'initialisation, aux quatre points d'entrée FETI (pour conserver aussi les branches statiques) et à `libmesh_update_init_cond`. Les assembleurs RHS dynamiques font directement un sous-pas PH. `libmesh_solve_linear_system` n'a ni cette option ni aucune dépendance au code Time_PH ; son parseur historique est restauré. Les fonctions PH partagées sont dans `Cpp/src/common/Time_PH/`.

| Exécutable | Responsabilité PH |
|---|---|
| `CArl_Time_PH_setup` | Vérification des grilles, génération des entrées et scripts |
| `CArl_build_intersections`, `CArl_assemble_coupling` | Assemblage du couplage, inchangés |
| `libmesh_init_dyn_lin_homogeneous__min_x_clamped`, `libmesh_init_dyn_lin_homogeneous__max_x_traction` | Assemblage direct des matrices aux pas PH |
| `CArl_FETI_setup_init` | Initialise et écrit phi(0) |
| `libmesh_assemble_rhs_dyn__min_x_clamped`, `libmesh_assemble_rhs_dyn__max_x_dirichlet` | Second membre mécanique complet (charge et historique Newmark) pour un sous-pas |
| `libmesh_solve_linear_system` | Un système linéaire K x = b ; un appel par sous-pas, aucun mode PH |
| `CArl_FETI_setup_finish` | Résidu initial, préconditionnement et première direction |
| `CArl_FETI_iterate` | Une itération FETI |
| `CArl_FETI_solution` | Relit phi convergé et exporte les deux C_i^T Lambda |
| `libmesh_update_init_cond` | Met à jour u, v, a après chaque solve ; superposition finale dans RECONSTRUCT |
| `CArl_Time_PH_iterate_finish` | Vérifie les vitesses corrigées avant acceptation par run.sh |

Les deux exécutables spécifiques au temps sont les analogues des `CArl_Time_Mono_setup` et `CArl_Time_Mono_iterate_finish`. Les anciens binaires expérimentaux `CArl_Time_PH_interface`, `libmesh_init_time_ph`, `libmesh_solve_time_ph` ne sont plus construits. Il faut un nouveau setup / RunFolder, pas réutiliser un ancien run.sh.

La boucle des sous-pas appartient au driver `run.sh` généré par `CArl_Time_PH_setup`. À chaque phase FREE, LINKED (une action du Schur) ou CORRECT, le pilote réinitialise le compteur de chaque domaine puis lit `CompletedSubsteps` dans `Time_PH_state_A.dat` ou `Time_PH_state_B.dat`. Tant que le compteur est inférieur à `Substeps` (1 ou m), il effectue indépendamment :

1. `libmesh_assemble_rhs_dyn__...` : charge et historique du sous-pas précédent, export de `local_i_rhs.petscvec`.
2. `libmesh_solve_linear_system -i linear_i.txt` : une résolution en déplacement. Le fichier `linear_i.txt` contient seulement `SysMatrix`, `SysRHSVector`, `OutputBase`, `SysEps`, `SysIterDiv`. Les options PETSc ordinaires (CG/Jacobi, norme non préconditionnée, initialisation à zéro) sont passées en ligne de commande. Le solveur vérifie sa convergence avant export.
3. `libmesh_update_init_cond` : relit le déplacement et l'ancien état, calcule les vitesses et accélérations Newmark et sauvegarde la trajectoire. Au dernier sous-pas, exporte la vitesse terminale sous le nom FETI historique.

Les assembleurs RHS et `libmesh_update_init_cond --time-ph` reçoivent uniquement leur fichier de configuration de domaine (`-i domain_A.txt` ou B) et lisent la phase, le macro-pas et le sous-pas dans le fichier d’état local. Le pilote incrémente le compteur après la réussite de la mise à jour Newmark, puis relit le fichier pour décider de poursuivre ou de s’arrêter. L’état est réinitialisé pour chaque nouvelle direction FETI, et les trajectoires liées repartent d’un état nul. Ne pas éditer ces fichiers pendant le calcul.

En fin de CORRECT, `libmesh_update_init_cond --time-ph` (phase RECONSTRUCT lue dans l’état local) superpose les trajectoires dans scratch. La validation indépendante de la continuité des vitesses est inchangée. Les fichiers temporaires de travail et les trajectoires sont nettoyés après acceptation. Chaque sous-pas recharge ses matrices et crée son propre KSP : plus de lancements MPI et d'E/S que dans la version autonome, mais aucune logique temporelle dans le solveur linéaire. La matrice effective est assemblée une seule fois par domaine, pas à chaque sous-pas.

LOCAL : renseigner `Time_PH_solver/Barre_traction/LOCAL_setup_Time_PH_solver.txt` et `FETI_solver/LOCAL_setup_FETI_solver.txt`, puis :

```bash
. scripts/LOCAL_Time_PH_check_install_traction_dyn_test_Barre.sh
. scripts/LOCAL_Time_PH_FETI_launch_coupled_solver.sh
```

Le premier vérifie les grilles et génère les inputs, puis assemble les matrices. Le deuxième résout le calcul préparé. Les paramètres sont figés au setup ; pour les modifier, choisir un nouveau `RunFolder` et relancer les deux scripts. Ne pas modifier les fichiers générés dans `RunFolder/inputs/`. Les maillages spatiaux et paramètres physiques doivent également rester inchangés pendant l'assemblage. Utiliser un dossier de calcul neuf : les anciens scripts générés ne sont pas compatibles avec cette interface.

PBS : renseigner `PBS_setup_Time_PH_solver.txt`, `FETI_solver/PBS_setup_FETI_solver.txt` et `common_script_time_ph.pbs`. Puis :

```bash
. scripts/PBS_Time_PH_check_install_traction_dyn_test.sh
```

Le setup C++ à un rang s'exécute **avant qsub**, sur le noeud de soumission ; il doit pouvoir initialiser libMesh/MPI en mode singleton. Si le cluster interdit cette opération, faire adapter ce lancement par l'administrateur (ou exécuter le setup sur un noeud interactif autorisé). Le premier job `PH_prepare` effectue l'assemblage, puis soumet les jobs suivants par `qsub -W depend=afterok:...`. Le fichier `PBS_job.dat` contient l'identifiant initial ; `pbs/jobs.log` enregistre tous les jobs successeurs, leurs macro-pas, itérations, phases et dépendances. Les jobs A et B sont distincts et peuvent être exécutés simultanément par PBS. Adapter les modules, le walltime et les ressources par job au cluster. L'ancien lanceur PBS « solve-only » est désormais un alias du lancement complet ; il ne peut plus réutiliser une matrice effective d'un autre calcul.

### Chaîne PBS à jobs indépendants

Le setup fige `Time_PH_PBS_dispatch.sh` dans le RunFolder sous le nom `pbs_dispatch.sh`. `run.pbs` appelle `run.sh --pbs-stage ...` ; les mêmes fonctions numériques que LOCAL exécutent chaque phase. Il n'y a pas de job contrôleur permanent ni de polling de `qstat` dans une allocation. Un job soumet ses successeurs avant de quitter ; `afterok` les libère seulement à la terminaison réussie de leurs prédécesseurs.

```text
PH_prepare
  -> FETI_setup_init
  -> Solver_A_FREE + Solver_B_FREE
  -> FETI_setup_fin (afterok:A:B)
     -> Solver_A_LINKED + Solver_B_LINKED
     -> FETI_iterate (afterok:A:B)
        -> nouvelle paire LINKED si ITERATING
        -> FETI_solution si CONVERGED
  -> Solver_A_CORR + Solver_B_CORR
  -> PH_reconstruct (afterok:A:B ; orchestration seule)
  -> Reconstruct_A + Reconstruct_B
  -> PH_iter_finish (afterok:A:B ; vérification puis publication)
  -> FETI_setup_init du prochain macro-pas, ou FINISHED
```

`ParallelDomains YES` donne aux deux solveurs le même prédécesseur, sans dépendance mutuelle ; `NO` ajoute une dépendance de B sur A. Chaque solveur conserve sa boucle locale pilotée par `Time_PH_state_A.dat` ou `Time_PH_state_B.dat`. Les trois sous-exécutables RHS/solve/Newmark ne sont pas chacun des jobs PBS : ils s'exécutent successivement dans le job du domaine. Les noms courts des jobs (15 caractères maximum) conviennent aux variantes PBS anciennes.

Conditions : le cluster doit autoriser `qsub` depuis les noeuds de calcul, les dépendances `afterok`, et un système de fichiers partagé accessible au même chemin sur tous les noeuds. `ScriptFile` s'applique à chaque job et doit être compatible avec `MPILaunchA/B/Interface`. La simultanéité effective dépend de la disponibilité des ressources. Les latences de file sont plus importantes qu'avec une allocation unique, notamment si FETI converge en beaucoup d'itérations.

Suivi depuis le RunFolder :

```bash
qstat -u "$USER"
tail -f pbs/jobs.log
watch -n 2 'cat Time_PH_progress.dat Time_PH_state_A.dat Time_PH_state_B.dat'
```

`pbs/jobs.log` : identifiant PBS, nom court, macro-pas, itération, phase, dépendances. `pbs/logs/` contient les stdout/stderr PBS distincts (écriture éventuellement différée par PBS). Les logs locaux `scratch/step_N/` restent inchangés. En cas d'échec ordinaire, `pbs/failed_<jobid>.dat` et `pbs/failure.lock` signalent l'erreur ; les successeurs `afterok` peuvent rester en attente ou être supprimés par PBS selon sa version. Consulter `qstat -f` et supprimer au besoin les jobs résiduels avec `qdel` sur leurs identifiants. Annuler une simulation ne consiste plus à supprimer uniquement le premier job : vérifier la chaîne encore active. En cas de kill brutal, les fichiers de suivi peuvent rester obsolètes. Pas de reprise automatique ; le wrapper demande à PBS de ne pas relancer automatiquement un job (`#PBS -r n`).

Les tests `python3 tests/validate_ph_setup.py` utilisent un ordonnanceur factice qui exécute les scripts PBS avec un graphe de dépendances `afterok` et des exécutables numériques factices. Ils ne constituent pas une validation du serveur PBS, de MPI ou de libMesh/PETSc réels.


### Cas fournis

| Configuration | Pas A | Pas B | m | Macro temporel |
|---|---:|---:|---:|---|
| `LOCAL_setup_Time_PH_smoke.txt` | 2 | 10 | 5 | A |
| `LOCAL_setup_Time_PH_m1.txt` | 400 | 400 | 1 | A (égalité) |
| `LOCAL_setup_Time_PH_m5.txt` | 80 | 400 | 5 | A |
| `LOCAL_setup_Time_PH_m5_Bmacro.txt` | 400 | 80 | 5 | B |

Pour lancer un cas nommé sans changer le fichier par défaut :

```bash
PH=../examples/coupled_traction_dyn_test/Time_PH_solver/Barre_traction
./CArl_Time_PH_setup -i "$PH/LOCAL_setup_Time_PH_smoke.txt"
bash "$PH/run_smoke_LOCAL/run.sh"
```

`run.sh` effectue automatiquement la préparation si elle n'a pas été faite. Les cas nommés contiennent leurs paramètres FETI directement. Pour PBS, utiliser `./CArl_Time_PH_setup -i "$PH/PBS_setup_Time_PH_m5.txt"` puis `qsub "$PH/run_m5_PBS/run.pbs"`. Les chemins GetPot ne doivent pas contenir d'espaces. `RunFolder` doit être neuf. `ParallelDomains YES` lance les deux groupes MPI simultanément durant la résolution ; `NO` les exécute successivement. En LOCAL, le nombre de rangs requis avec YES est au moins la somme des deux groupes. En PBS, chaque job dispose de sa propre allocation ; le modèle `ScriptFile` doit couvrir le nombre maximal de rangs utilisé par un job (par défaut un rang). L'assemblage spatial se fait sur un rang par exécutable, comme l'exemple initial, pour conserver la cohérence de la numérotation avec le couplage.

## 2. Formulation implémentée

Notations : A et B sont les domaines physiques de CArl. Signes `s_A=-1, s_B=+1`. Le multiplicateur FETI `phi` est le multiplicateur Lambda dans cette convention. Le domaine 1 (temps macro) peut être A ou B, le domaine 2 (temps micro) l'autre. `T=m*h`, `theta_j=j/m`. Les deux systèmes sont linéaires et les matrices ne changent pas dans le temps.

On utilise la reconstruction dimensionnellement cohérente de la formule fournie :

```
G = C_1 C_1^T
S^j = (1-theta_j) G Lambda^0
Lambda^j = G^{-1}(S^j + theta_j G Lambda^m)
         = (1-theta_j) Lambda^0 + theta_j Lambda^m
```

La dernière expression est la convention retenue dans le code. Elle permet d'éviter entièrement G et sa résolution ; si G est singulière, c'est l'interpolation directe qui est définie, pas une inverse de Gram. Ce n'est pas le `compute_Sj` du petit PH.

### Predictor : FREE

- Domaine macro : une résolution libre à l'instant terminal avec les charges physiques et son état accepté précédent.
- Domaine micro : m résolutions, de façon séquentielle dans le driver du domaine micro, avec charges physiques et `s_i (1-theta_j) C_i^T Lambda^0`.
- L'état libre complet (déplacement, vitesse, accélération) est enregistré pour chaque sous-pas. Les deux solveurs ne dépendent que de données connues au début du macro-pas, donc peuvent démarrer simultanément.
- Au tout premier macro-pas, `Lambda^0=0` (cas de la barre initialement au repos). L'initialisation par un multiplicateur non nul n'est pas encore proposée.
- Pour les macro-pas suivants, le fichier `ext_solver_i_rhs.petscvec` du macro-pas précédent est déjà `C_i^T Lambda^0`, préparé par FETI après convergence : pas de nouveau produit de couplage.

### Interface : setup_init, setup_finish et ITERATE / LINKED

FETI initialise `phi=0` pour l'inconnue du nouveau macro-pas et `r=C_A v_free,A - C_B v_free,B`.

Pour chaque direction p, les chargements positifs déjà exportés par les fonctions FETI sont `C_i^T p`. Le domaine macro intègre un pas à pleine amplitude ; le domaine micro intègre m sous-pas avec `theta_j C_i^T p`. La réponse liée part de **u=v=a=0 à chaque nouvelle phase LINKED** ; elle conserve l'histoire des sous-pas durant cet appel, pas celle des autres directions CG. Le dernier `libmesh_update_init_cond` renvoie uniquement la vitesse terminale positive à FETI, au même nom de fichier que FETI d'origine.

Le produit est exactement `q=C_A v_link,A + C_B v_link,B`. Les signes physiques ne sont appliqués que lors de la construction des solutions physiques. `Interface` dérive de `FETI_Operations` et réutilise les méthodes existantes `calculate_initial_r`, `calculate_initial_p`, `calculate_q`, `calculate_phi`, `calculate_r`, `calculate_z`, `calculate_p`, `calculate_scalar_data` et les exports. On conserve ainsi le CG réorthogonalisé de Thiago/Régis sans construire H_PH.

Nouveautés dans l'adaptateur : test d'un résidu initial nul ou inférieur au seuil absolu de vitesse, contrôle de `p.H.p>0` avant la division, contrôle KSP du préconditionneur, refus des résidus non finis, limites d'itérations, status explicite et contrôle du résidu non préconditionné. Les erreurs PETSc sont fatales dans les branches PH de ces exécutables. Le préconditionneur `Coupling_operator` est celui d'origine (résolution interne à tolérance serrée) ; `Coupling_operator_jacobi` est possible. Le cas `NONE` n'est pas pris en charge : le code FETI d'origine requiert le préconditionneur dans `calculate_z()`. La diagonale Jacobi est recalculée à chaque appel pour éviter le problème de drapeau de matrice non chargée dans le chemin de relecture d'origine.

### Corrector : FETI_solution, CORRECT, update_init_cond et iterate_finish

Après convergence, `CArl_FETI_solution --time-ph` exporte `C_i^T Lambda^m`. Chaque domaine effectue de nouveau uniquement la réponse liée, avec historique initial nul ; chaque état lié est additionné à l'état libre sauvegardé, avec le signe physique approprié. Ainsi :

```
U_A^j = V_A^j - W_A^j,    U_B^j = V_B^j + W_B^j
```

et de même pour vitesse et accélération. Il n'y a ni relecture de conditions non homogènes ni nouvelle résolution *libre* au correcteur. Les charges physiques sont déjà incluses dans la trajectoire libre. On ne cumule pas encore les trajectoires des directions de recherche pour éviter le dernier solveur ; c'est une optimisation ultérieure.

`CArl_Time_PH_iterate_finish` recalcule le saut réel des vitesses corrigées, indépendamment de la récurrence CG. Les résultats sont d'abord écrits dans scratch ; ils ne sont publiés que si les deux correcteurs et ce test réussissent. Le multiplicateur courant et les états corrigés deviennent les états initiaux du macro-pas suivant. Le compteur est incrémenté seulement après ces opérations ; la boucle s'arrête exactement après `nmacro` macro-pas.

Nombre de résolutions mécaniques si k directions CG sont nécessaires : macro k+2, micro m(k+2). Deux appels de préparation de matrices une seule fois au début, sans résolution mécanique. Chaque résolution appelle le solveur linéaire historique une fois, avec assemblage RHS et mise à jour Newmark dans deux autres processus. Les matrices sont relues, et le KSP recréé à chaque sous-pas. Les deux domaines peuvent travailler en parallèle durant FREE, LINKED, CORRECT et RECONSTRUCT. Le solveur d'interface synchronise leurs vitesses terminales, sans communication entre domaines aux sous-pas intermédiaires.

## 3. Matrices effectives et données spatiales

Le setup lit et vérifie les deux fichiers `TimeDiscretizationA/B` et les deux fichiers `NewmarkParametersA/B` avant tout assemblage. Il vérifie les temps initiaux, finaux, la positivité des pas, le rapport entier de sous-cyclage et la cohérence des nombres de pas. Il désigne comme macro temporel le domaine avec le grand pas (A en cas d'égalité). `SystemTypeA/B` reste indépendant : il détermine les pondérations spatiales Arlequin.

Le setup copie une seule fois les quatre fichiers d'entrée dans `RunFolder/inputs/` pour figer les données du calcul, y compris si le job PBS attend en file. Il génère `domain_A.txt`, `domain_B.txt`, `interface.txt`, `intersections.txt`, `assemble_coupling.txt` et `Time_PH_grids.dat`. Les deux fichiers de domaine contiennent le même chemin de grille et de Newmark pour l'assemblage et les mises à jour temporelles, ainsi que `TimeRole` et `Substeps`. Le fichier interface indique les deux rôles, le rapport m et le nombre de macro-pas.

La branche PH des deux assembleurs historiques reprend l'assemblage libMesh de Time_Mono avec les paramètres propres à chaque domaine : `set_newmark_parameters`, assemblage de M/K/D pondérées puis `compute_matrix()`. Il ajoute directement la pénalité P sur les DDL des conditions limites et exporte la matrice :

```
Keff_i = K_i + P_i + M_i/(beta_i*dt_i^2) + gamma_i*D_i/(beta_i*dt_i)
```

Il exporte simultanément le vecteur de chargement imposé (pénalité sur les DDL prescrits, zéro ailleurs), les matrices physiques et les conditions initiales. Aucun calcul de pénalisation par différence de matrices, aucune lecture de Time_Mono. Les matrices et les intersections sont générées dans `RunFolder`, avant la résolution. Le solveur linéaire charge directement la matrice effective `*_sys_mat.petscmat` ainsi assemblée. Il ne la reconstruit plus.

**Limitation des chargements :** reprise des BC géométriques de `Barre_traction` : `CLAMPED_Z0`, `PRESCRIBED_Z5`, `NONE`. Pour les deux premières, sélection des noeuds par coordonnées avec tolérance 1e-6 comme dans l'ancien assemblage. B est soumis au déplacement sinusoïdal (amplitude 1, omega 17500, un cycle, temps absolu) par pénalisation. Charges volumiques, tractions indépendantes et autres BC restent à généraliser. Pas de changement vers le relèvement exact du petit PH.

Le sous-cyclage réutilise `newmark_kinematic_conversion.cpp` pour la vitesse et les mêmes relations Newmark que `advance_newmark_response` du petit PH. Le KSP mécanique est par défaut CG + Jacobi avec résidu non préconditionné et tolérances configurables. Le driver fournit les options PETSc du solveur historique `init("sys")` (préfixe littéral `sys` dans libMesh 1.1.0) : `-sysksp_type cg -syspc_type jacobi -sysksp_norm_type unpreconditioned -sysksp_atol 1e-50 -sysksp_initial_guess_nonzero false`. Les tolérances relatives et nombres d'itérations sont dans les fichiers linéaires. Source du comportement libMesh : https://github.com/libMesh/libmesh/blob/v1.1.0/src/solvers/petsc_linear_solver.C (init et solve). Les matrices réelles doivent être inversibles ; aucun mode rigide FETI n'est traité.

## 4. Pourquoi CG peut être conservé (hypothèses)

Pour cette version, on restreint explicitement les paramètres Newmark à l'accélération moyenne `beta=1/4`, `gamma=1/2`. On suppose M symétrique définie positive, D et K+P symétriques semi-définies positives, et un espace de multiplicateurs sans noyau commun (en particulier si la matrice de couplage du domaine macro est de plein rang ligne). Ce sont des hypothèses sur les modèles, pas des conséquences de n'importe quel maillage.

Soit R_m l'application d'une force constante f à la vitesse terminale de la réponse démarrant à zéro et soumise à la rampe f_j=j*f/m. Pour l'accélération moyenne, on a

```
(u_j-u_{j-1})/h = (v_j+v_{j-1})/2 = vbar_j
(v_j-v_{j-1})/h = (a_j+a_{j-1})/2 = abar_j.
M (a_j-a_{j-1})/h + D abar_j + (K+P) vbar_j = f/T.
```

La dernière relation est la différence des équilibres aux deux extrémités, car la force initiale de la réponse liée est nulle. Produit scalaire avec `h*abar_j`, puis sommation sur j :

```
f^T v_m / T = 1/2 a_m^T M a_m + 1/2 v_m^T (K+P) v_m
               + h sum_j abar_j^T D abar_j >= 0.
```

Donc R_m est positive au sens quadratique. Sa symétrie résulte du fait que, pour l'intégration trapézoïdale à état initial nul, le transfert discret force-vitesse est `d(z) [K+P + d(z) D + d(z)^2 M]^{-1}`, avec `d(z)=2/h*(1-z)/(1+z)` en série formelle en retard z. Chaque coefficient matriciel est symétrique, puisque le crayon est symétrique et inversible en z=0. Une rampe scalaire préserve cette symétrie.

Le Schur est `H_PH=C_A R_A C_A^T + C_B R_B C_B^T`. Sa contribution macro vaut `gamma/(beta*T) C_macro Keff_macro^{-1} C_macro^T`; si C_macro est de plein rang ligne et Keff_macro SPD, elle est strictement positive. Sinon, il faut vérifier l'absence de noyau commun des deux contributions. Les matrices réelles de l'exemple ont rang ligne 36 pour C_A et C_B (calcul numérique). Cela explique la restriction de Newmark ; des paramètres généraux ou un problème non linéaire nécessiteraient une nouvelle justification ou un autre Krylov (p. ex. GMRES). Les résolutions KSP approchées et le préconditionneur approché introduisent des erreurs numériques ; le test de courbure et la vérification finale ne remplacent pas l'hypothèse SPD théorique.

## 5. Résultats et diagnostic

Sous `RunFolder/Results/` :

- `coupled_solution_A_<n>.petscvec` et B : **déplacements corrigés** aux instants de chaque maillage natif (pas d'interpolation artificielle du domaine macro). Les deux séries ont donc des longueurs différentes si m>1. Le fichier `_0` est l'état initial.
- `lambda_<k>.petscvec` : multiplicateur à la fin du macro-pas k.
- `FETI_convergence_<k>.dat` : historique du résidu scalaire FETI.
- `PH_velocity_jump.dat` : six colonnes `macro_step norm_jump norm_CAvA norm_CBvB norm_initial_residual acceptance_bound`.
- `Time_PH_state.dat` (à la racine du RunFolder) : nombre de macro-pas acceptés.

### Suivi de l'avancement (LOCAL et PBS)

À la racine du `RunFolder`, le setup initialise les instantanés `Time_PH_progress.dat`, `Time_PH_state_A.dat` et `Time_PH_state_B.dat` à `WAITING`. Le script `run.sh` généré les actualise. Les états locaux servent désormais au pilotage, et le suivi global reste informatif :

- `Time_PH_progress.dat` : macro-pas courant (`MacroStep`), total (`MacroSteps`), macro-pas acceptés (`AcceptedMacroSteps`), phase (`Phase`), itération FETI active (`FETIIteration`, numérotée à partir de 1), nombre d'itérations FETI déjà achevées dans ce macro-pas (`CompletedFETIIterations`), statut et horodatage UTC. `FETIIteration=0` signifie qu'aucune application de la direction CG n'est active ; un résidu initial déjà convergé donne 0 itération. `Time_PH_progress.log` conserve l'historique global des changements de phase et des itérations.
- `Time_PH_state_A.dat` et `Time_PH_state_B.dat` : domaine, rôle temporel automatique, macro-pas, phase, itération FETI, sous-pas courant (`Substep`), nombre total de sous-pas (`Substeps`), nombre terminé dans cette phase (`CompletedSubsteps`), indice sur le maillage local (`LocalTimeStep`), opération, statut et date UTC. Ces fichiers sont aussi des entrées des assembleurs RHS et de la mise à jour Newmark ; le script les relit pour arrêter la boucle locale lorsque `CompletedSubsteps == Substeps`. Il est le seul écrivain de chaque fichier (un worker par domaine). Les deux instantanés sont réinitialisés avant le lancement des deux solveurs, y compris en mode séquentiel. Un indice 0 signifie qu'aucun sous-pas individuel n'est en cours (attente, préparation, reconstruction). Les indices pendant FREE, LINKED et CORRECT sont provisoires : ils ne représentent pas des pas physiques acceptés. Après publication, la phase `ACCEPTED` indique l'état validé de chaque domaine. Entre deux phases locales, les fichiers locaux conservent la dernière phase locale ; consulter le fichier global pour la phase courante.
- `scratch/step_<k>/A_LINKED.log` et `B_LINKED.log` : historique des opérations et des sous-pas, avec numéro FETI. Les fichiers `*_FREE.log`, `*_CORRECT.log`, `*_RECONSTRUCT.log` sont aussi annotés. Les opérations `ASSEMBLE_RHS`, `SOLVE_LINEAR_SYSTEM` et `UPDATE_NEWMARK` sont signalées avant leur lancement, et `SUBSTEP COMPLETED` n'est écrit qu'après la mise à jour Newmark réussie.
- `Time_PH_state.dat` : inchangé, compteur entier des macro-pas acceptés seulement.

Exemple de suivi depuis le RunFolder :

```bash
watch -n 2 'cat Time_PH_progress.dat Time_PH_state_A.dat Time_PH_state_B.dat'
tail -f Time_PH_progress.log
# Exemple au macro-pas 12, domaine B :
tail -f scratch/step_12/B_LINKED.log
```

Les instantanés sont remplacés par renommage atomique sur le même système de fichiers ; A et B ne partagent pas de fichier d'écriture et le parent écrit seul le suivi global. Les trois instantanés ne sont cependant pas une transaction commune. En LOCAL, les erreurs ordinaires de résolution sont signalées par `FAILED` et le script s'arrête après avoir attendu les deux domaines. En PBS, un job en échec retourne un code non nul et bloque ses successeurs `afterok` ; le premier worker en échec marque le suivi global `FAILED`. Le frère A/B déjà lancé peut terminer indépendamment. Une interruption brutale (arrêt PBS, SIGKILL, panne, etc.) ou un problème d'écriture peut laisser un ancien instantané ; vérifier `qstat`, les horodatages et les logs. Pendant la préparation initiale, les instantanés locaux restent `WAITING` ; les logs d'assemblage permettent de suivre cette phase. Aucun mécanisme de reprise n'est ajouté. Le pilotage ajoute une lecture locale du compteur par sous-pas et par opération RHS/Newmark, mais ni réassemblage ni lancement MPI supplémentaire. Une incohérence de phase, de sous-pas ou de compteur entraîne un arrêt ; ces fichiers ne sont pas un mécanisme de reprise. Recompiler `CArl_Time_PH_setup`, les deux assembleurs RHS et `libmesh_update_init_cond` (ou `make`), puis choisir un nouveau RunFolder afin de générer les nouveaux scripts. Les anciens scripts transmettant `--step`, `--mode` et `--substep` ne sont pas compatibles avec cette évolution.

Le critère de convergence de FETI est soit la tolérance absolue de norme d'interface, soit le double test : rho <= `CoupledConvAbs` ou rho/rho0 <= `CoupledConvRel` **et** ||r|| <= `InterfaceCheckAbs + InterfaceCheckRel*||r0||`. Le contrôle final est ||C_A v_A - C_B v_B|| <= `InterfaceCheckAbs + InterfaceCheckRel*max(||r0||,||C_A v_A||,||C_B v_B||)`. Rho est une forme quadratique (pas une norme). Les seuils ont été resserrés par rapport à Time_Mono : ils sont configurables, à vérifier sur ton calcul réel.

Sous `scratch/step_<k>/` : les états `accepted_A/B_{disp,vel,acc}.petscvec`, RHS d'interface finales, vecteurs du dernier solveur, `interface.log`, journaux des solveurs locaux. `assembly_A.log`, `assembly_B.log`, `intersections.log`, `assemble_coupling.log` sont à la racine de RunFolder. En cas d'échec, le script ne poursuit pas ; ne pas confondre des fichiers écrits dans scratch avec des résultats acceptés. Les vecteurs temporaires de recherche, seconds membres de travail et trajectoires libre/liée sont nettoyés après acceptation (les états physiques et les informations de diagnostic restent). Sur un très grand cas, surveiller l'espace disque. Pas de reprise automatique dans cette première version ; `run_started` empêche une relance destructive. En cas d'interruption, les macro-pas acceptés restent disponibles. La publication des fichiers et du compteur n'est pas une transaction atomique multi-fichiers en cas de coupure brutale ; se fier au compteur, pas uniquement à la présence d'un résultat.

## 6. Fichiers ajoutés/modifiés

- `Cpp/src/include/Time_PH_common.h` : lecture des grilles, parseurs et utilitaires.
- `Cpp/src/execs/CArl_Time_PH/CArl_Time_PH_setup.cpp` : création des fichiers et orchestration LOCAL/PBS.
- `Cpp/src/execs/CArl_Time_PH/CArl_Time_PH_iterate_finish.cpp` : point d’entrée du contrôle terminal.
- `Cpp/src/include/Time_PH_entrypoints.h` : branche PH explicite et retrait de l’option avant l’initialisation libMesh.
- `Cpp/src/common/Time_PH/Time_PH_FETI.cpp` : adaptateur utilisant les opérations FETI existantes.
- `Cpp/src/include/Time_PH_local_state.h` : lecture et validation de l’état temporel local.
- `Cpp/src/common/Time_PH/Time_PH_local.cpp` : assemblage RHS et mise à jour Newmark d'un seul sous-pas, superposition finale ; aucun KSP.
- `Cpp/src/common/Time_PH/Time_PH_assembly.cpp` : assemblage mécanique direct conservé de la version autonome.
- `Cpp/src/execs/CArl_FETI/` et `Cpp/src/execs/ext_solver_libmesh/` : points d’entrée historiques ; branches statiques conservées dans FETI, ancien solveur linéaire et parseur génériques restaurés.
- `Cpp/CMakeLists.txt` : bibliothèques d’objets PH et liens vers les exécutables historiques.
- `Cpp/examples/coupled_traction_dyn_test/Time_PH_solver/Barre_traction/` : exemples isolés, maillages temporels et script PBS.
- `Cpp/tests/validate_time_ph.py`, journal historique `Cpp/tests/validation_ph_strict_algebra.log` (archive de provenance) : contrôle algébrique indépendant et données de provenance.

Les fichiers `FETI_operations*.cpp`, les opérations de couplage spatial et l'assemblage PH direct sont inchangés. Les cibles, sources, parseurs, scripts et exemples propres à Time_Mono ont été retirés. Les anciens branchements de couplage vitesse Time_Mono ont été retirés des parseurs/du setup FETI ; les branches FETI statiques sont conservées. Le solveur générique d'origine reçoit uniquement un contrôle d'erreur/convergence. Les données historiques sont conservées uniquement dans les fixtures du test algébrique.

## 7. Validation effectuée et validation à faire

Commande du contrôle indépendant :

```sh
cd Cpp
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 tests/validate_time_ph.py
```

Ce test facultatif utilise NumPy/SciPy (pas de dépendance Python du code de production). Il lit les fichiers binaires PETSc de l'exemple (32 bits entiers, réels double), vérifie l'extraction de P (12 DDL A, 4 DDL B), compare la superposition à un système global indépendant écrit en u,v,a sur 30 cas aléatoires (graine 60211, m=1,2,3,5,10 et deux rôles), puis vérifie H sur les vraies matrices et 3 macro-pas pour cinq paires de grilles : (1,1), (1,2), (1,5), (1,10), (5,1). H est construit explicitement **dans le test uniquement**. Écart relatif maximal au système global indépendant ~9,88e-12 ; asymétrie relative max ~3,88e-15 sur ces systèmes. Sur les matrices réelles, les cinq H sont numériquement SPD (couplages rescalés par un même facteur positif pour le test), saut de vitesse relatif max ~6,82e-13 et écart à un rejeu intégral max ~5,69e-14. Le journal contient les empreintes des données et versions. Le test valide la formule et le cas de pénalisation, pas le code C++ exécuté, pas la convergence du solveur parallèle réel.

Les journaux de validation historiques cités ci-dessous sont conservés dans le ZIP Time-PH d’origine et dans l’archive de provenance livrée séparément ; ils ne sont pas des résultats de la branche fusionnée.

Le test historique `validate_time_ph.py` utilise les matrices archivées dans `Cpp/tests/fixtures/Barre_traction` comme **jeu de données de validation indépendant**, pas comme données d'entrée du nouveau code. Il ne vérifie donc pas le nouvel assemblage direct. La vérification actuelle de la préparation est reproductible via `python3 Cpp/tests/validate_ph_setup.py` depuis la racine : compilation du setup C++ avec un shim de GetPot/libMesh, quatre configurations valides, quatre invalides rejetées avant création du dossier, scripts générés et propagation d'un échec simulé d'assemblage. Voir `Cpp/tests/validation_ph_strict_driver.log` pour les résultats de l’orchestration avec les noms historiques et `Cpp/tests/validation_ph_strict_algebra.log` pour le test algébrique rejoué. Le nouveau code libMesh/PETSc n’a pas été compilé ici avec les bibliothèques réelles. Le suivi d’avancement est testé par lecture des instantanés pendant les appels des exécutables factices, et par vérification des compteurs et des logs ; voir `Cpp/tests/validation_ph_progress_driver.log` (version précédente). Le pilotage local par état est vérifié par `Cpp/tests/validate_ph_local_state.py` (lecteur C++ avec shim, cas valides et invalides), et par `Cpp/tests/validate_ph_setup.py` mis à jour (appels locaux sans arguments temporels). Voir les journaux `validation_ph_local_state.log` et `validation_ph_state_driver.log` pour les cas effectivement terminés.

Ordre de validation conseillé dans ton Docker :

1. Recompiler toutes les cibles historiques partagées et les deux cibles Time_PH et vérifier les journaux assembly_A/B.log.
2. Lancer `smoke`, contrôler `Time_PH_state.dat=2`, les 3 déplacements A et 11 déplacements B (incluant n=0), les deux historiques FETI et les deux sauts de vitesse.
3. Lancer m=1, comparer aux résultats Time_Mono vitesse aux mêmes instants (attention à son ancien pas supplémentaire et aux seuils FETI différents). Comparer aussi les états u,v,a et Lambda si disponibles.
4. Lancer m=5 puis échanger les rôles temporels A/B ; comparer à la version autonome déjà testée, aux mêmes tolérances et instants. Les résultats ne sont pas censés être identiques à Time_Mono pour m>1 : le test algébrique indépendant correspond à la nouvelle interpolation, pas au `compute_Sj` dynamique du petit PH.
5. Tester plusieurs nombres de rangs, d'abord avec `ParallelDomains NO`, puis `YES` en veillant aux ressources. Vérifier invariance des états à la tolérance des solveurs et absence de changement de numérotation.
6. Tester PBS et mesurer les temps réels. Les diagnostics énergétiques du petit PH et l'accumulation des trajectoires liées par direction CG restent à ajouter après cette validation.
