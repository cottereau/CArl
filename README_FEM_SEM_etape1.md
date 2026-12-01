# CArl Time PH — étape 1 : barre libre et assemblage FEM–SEM

Paquet de modifications à appliquer à `CArl-romain-Time-PH(1).zip`. Aucun binaire précompilé. Les exemples Barre_traction sont conservés. Le code SEM3D n'est pas modifié par ce paquet et le couplage réel n'est PAS encore exécutable.

## Installation et essais

Depuis le Docker utilisateur dev, sauvegarder le dossier CArl, placer l'archive de modifications dans /workspace, puis :

```bash
cd /workspace
cp -a CArl-romain-Time-PH CArl-romain-Time-PH_avant_FEM_SEM
unzip -o CArl_PH_SEM_etape1.zip -d CArl-romain-Time-PH
cd CArl-romain-Time-PH/Cpp/bin
cmake ..
make -j2
```

Utiliser un dossier RunFolder neuf pour chaque essai. Exécuter les commandes suivantes depuis Cpp/bin, arrêter si une étape échoue.

```bash
set -e
base=../examples/coupled_traction_dyn_test/Time_PH_solver/Barre_libre
ph="$base/LOCAL_setup_Time_PH_smoke.txt"
bash ../examples/scripts/Time_PH_setup_from_input.sh "$ph" LOCAL
root=$(awk '$1=="RunFolder" {print $2}' "$ph")
bash "$root/prepare.sh"
bash "$root/run.sh"
```

Recommencer avec `LOCAL_setup_Time_PH_smoke_box.txt`, puis `LOCAL_setup_Time_PH_m5.txt` et `LOCAL_setup_Time_PH_m5_box.txt`. Les essais smoke (2 macro-pas) vérifient le démarrage, pas la propagation jusqu'au recouvrement. Les m5 (80 macro-pas) permettent de comparer les trajectoires et les sauts de vitesse PH des deux assembleurs. Comparer les champs physiques après prise en compte des numérotations différentes du médiateur. Examiner `assembly_A.log` (aire attendue 0.01, résultante unitaire 1, aucun DDL pénalisé), `assembly_B.log` (aucun DDL pénalisé), `assemble_coupling.log`, `Time_PH_progress.dat` et `PH_velocity_jump.dat` dans les dossiers de pas. Les fichiers PBS restent disponibles pour essais ultérieurs. Les noms de certains exécutables historiques contiennent encore clamped/dirichlet, mais leur comportement PH dépend de BoundaryType.

## Chargement

Le nouveau `TRACTION_Z0` assemble par quadrature surfacique le vecteur de traction unitaire, normalisé par l'aire de la face. Amplitude = force totale en N. Loi : F0 sin(omega t) sin²(pi t/T), 0 <= t < T = cycles * 2pi/omega ; zéro ailleurs. t0=0 pour les exemples. Aucune pénalisation pour TRACTION_Z0 ou NONE. Le comportement de la sollicitation historique est conservé. Le chargement est sur une zone de poids 1. Les paramètres de couplage (CouplingWidth=0.2e-3 et CouplingRigidity=30e9) restent ceux de l'archive, indépendamment de la longueur géométrique du recouvrement (0.2 m).

## Assembleur exact sur boîtes

`CArl_assemble_coupling_box_exact -i fichier.txt`, clés MapA, MapB, MediatorMap, CouplingWidth, CouplingRigidity, OutputFolder (dossier existant). Le setup écrit ce fichier lorsque CouplingBoxMediatorMap est renseigné. Sorties coupling_matrix_macro.petscmat, coupling_matrix_micro.petscmat, coupling_matrix_mediator.petscmat (macro/micro = appellations spatiales historiques, A/B dans cet exemple). Format PETSc AIJ binaire réel double, index 32 bits, big endian, avec .info. Vérifié par lecteur indépendant mais pas encore lu par le PETSc cible.

Format d'une carte : `CARL_BOX_MAP_V1 ndofs nelements` puis pour chaque élément `p xmin xmax ymin ymax zmin zmax`, puis (p+1)^3 lignes `id_x id_y id_z` (indices globaux à partir de zéro, x varie le plus vite, puis y puis z). Noeuds GLL sur [-1,1], p=1 équivalent à Q1. Les IDs doivent correspondre exactement aux vecteurs du solveur ; une carte géométrique seule est insuffisante. Tous les éléments sont des boîtes affines, conformes, sans recouvrement interne. Degrés 1–8 acceptés, limites de taille codées. Export FEM des véritables DDL libMesh, export SEM natif restant à écrire. Médiateur fourni : deux Q1 dans le recouvrement avec numérotation indépendante. Le noyau calcule les intersections triples, puis intègre L2 + 2*kappa*epsilon(w):epsilon(u), avec ceil((max(pC+pA,pC+pB,2pC)+1)/2) points de Gauss par direction. Intégration polynomialement exacte dans ces hypothèses (en arithmétique exacte), calcul en double. Non applicable aux hexas courbes, rotations générales, tétraèdres ou maillages non conformes. Pas d'assemblage parallèle ni accélération spatiale pour l'instant.

## Domaine B SEM3D : configuration préparée, non validée

`Barre_libre_FEM_SEM/SEM_B` : 13 éléments géométriques (un dans le recouvrement, douze hors), p=4, densité 1250 dans [2.4,2.6] et 2500 hors recouvrement, Vp=3651.4837 et Vs=2236.068 constants. En élasticité isotrope linéaire, ceci multiplie rho et les coefficients de Lamé par alpha, en conservant les vitesses d'ondes. Les fichiers doivent être essayés avec le mailleur natif, notamment la correspondance couche/matériau et la géométrie. Sans source, état initial nul attendu ; ce test ne valide pas la pondération. Pour alpha variable, utiliser des propriétés HDF5 interpolées aux GLL (non implémenté dans cet exemple) ; vérifier leur lecture, les valeurs de alpha, la positivité de la masse et la réponse à force imposée. Ne pas prendre alpha=0 aux DDL actifs sans traitement approprié.

```bash
cd /workspace/SEM-examples
mkdir -p Test_04_Barre_B_ponderee
cp /workspace/CArl-romain-Time-PH/Cpp/examples/coupled_traction_dyn_test/Time_PH_solver/Barre_libre_FEM_SEM/SEM_B/* Test_04_Barre_B_ponderee/
cd Test_04_Barre_B_ponderee
export PATH=/workspace/SEM-install/bin:$PATH
set -o pipefail
mesher < mesh.input 2>&1 | tee mesher.log
mkdir -p sem
for f in mesh4spec.*.h5; do if [ -f "$f" ]; then mv "$f" sem/; fi; done
ls -l sem/
# Seulement si le maillage et material.input existent :
mpirun -np 1 sem3d.exe 2>&1 | tee solver.log
```

## Contrat expérimental du solveur B externe (non implémenté côté SEM)

Le fichier `.txt.in` n'est PAS une configuration prête à exécuter. Le pilote CArl refuse un externe non validé ; ne pas passer ExternalSolverBValidated à YES pour contourner le contrôle. Aucun repli silencieux sur libMesh. Le chemin de l'adaptateur et du cas doit être absolu. Le cas proposé est A=macro et B=micro, B sans chargement physique. Le paramètre MeshB reste requis pour les métadonnées historiques ; il n'est pas utilisé pour fabriquer les DDL SEM. Le choix provisoire m=80 est un candidat, pas une limite de stabilité validée. Le fichier NewmarkParametersB reste requis par le chemin de reconstruction historique ; il ne signifie pas que l'intégrateur SEM natif utilise le Newmark implicite de libMesh.

L'exécutable externe doit assurer, à ses frais, le lancement MPI SEM, les erreurs, les fichiers atomiques et l'exacte correspondance des numérotations.

* `prepare -i domain_B.txt` : produire `OutputBaseInitCond` suivi de `_disp.petscvec`, `_vel.petscvec`, `_acc.petscvec` ; `OutputBaseMatrix` suivi de `_load_shape.petscvec` (vecteur nul du bon layout) et `_box.map` (carte native). L'état initial du benchmark est zéro. PETSc réel double/int32. L'assembleur est ensuite exécuté par CArl.
* `advance -i domain_B.txt --mode FREE|LINKED|CORRECT --step n --iteration k` : résoudre un macro-pas avec les micro-pas prescrits, lire RunFolder, TimeDiscretization, Substeps et SEMCase dans domain_B.txt. Le dossier de travail de données est RunFolder/scratch/step_n. FREE part de l'état accepté précédent (`scratch/step_(n-1)/accepted_B_{disp,vel,acc}.petscvec`, ou initial à n=1) et reçoit + (1-theta) fois la force précédente (`ext_solver_B_rhs.petscvec` du pas n-1 ; zéro à n=1). LINKED et CORRECT repartent à chaque appel d'un état nul, avec +theta fois la force courante (`ext_solver_B_rhs.petscvec` du pas n). Le signe B positif correspond à Time_PH_local.cpp. theta=(t-t_n)/DeltaT, à évaluer selon la convention temporelle effective de l'intégrateur. Ne pas réutiliser une réponse liée d'une autre itération.
* Pour chaque j=1..Substeps, produire `free_B_j_{disp,vel,acc}.petscvec`, `linked_work_B_j_{disp,vel,acc}.petscvec` ou `linked_final_B_j_{disp,vel,acc}.petscvec` suivant le mode. Tous les états doivent correspondre à l'instant physique convenu. FREE exporte `ext_solver_u0_B_sys_sol_vec.petscvec`, les autres `ext_solver_B_sys_sol_vec.petscvec` : il s'agit de la VITESSE terminale et non du déplacement. Le pilote existant reconstruit FREE+CORRECT pour B. Si le schéma SEM exige un état interne additionnel ou décalé, il faut adapter ce contrat ou exporter un état complet compatible avec la superposition avant de valider.

Restent à implémenter dans SEM : export réel GLL avec numérotation MPI/ownership, injection d'efforts après calcul des forces internes et avant assemblage MPI (éviter les doubles comptages), contrôle du pas et des instants d'évaluation du chargement, état de reprise complet et vitesse terminale au macro-instant. Vérifier notamment le décalage de demi-pas du schéma natif, la stabilité CFL, la superposition (direct=FREE+CORRECT), la symétrie et la positivité de l'opérateur d'interface pour justifier le gradient conjugué, et la conservation du bilan de quantité de mouvement. Un changement de schéma peut nécessiter une adaptation mathématique de PH, pas seulement un changement de format de fichier. Pas de garantie avant ces tests.

## Vérifications effectuées dans l'environnement de génération

Depuis Cpp :

```bash
python3 tests/validate_box_exact.py
python3 tests/validate_ph_setup.py --setup-only
```

Premier test : C++11 (GCC 14.2.0), Python 3.13.5, NumPy 2.3.5 sur Debian ; trois cas finis (dont barre, cartes synthétiques avec numérotation permutée), comparaison indépendante par intégration polynomiale sur un élément, transfert des champs constants et affines, symétrie et valeurs propres positives de C_C sur ces cas, rejet d'une couverture incomplète. Journaux historiques dans Cpp/tests/validation_fem_sem_etape1/ du ZIP d’origine et de l’archive de provenance séparée. Le manifeste FEM_SEM_etape1_manifest.json décrit le paquet historique, pas les empreintes des sources fusionnées. Les constantes de test du noyau sont normalisées (kappa=3, ell=0.2), pas les valeurs de production. Ce n'est pas un test de l'opérateur PH complet. Deuxième test : compile le setup C++11 avec un shim GetPot/libMesh et simule la préparation MPI/PBS. Vérifie scripts Bash, grilles et échecs, génération barre libre, garde externe. Pas de calcul mécanique réel. Le test historique complet du driver a dépassé la limite de temps de l'environnement ; résultat non établi. Aucun accès au Docker ARM64 cible, ni à ses installations PETSc/libMesh ; la compilation complète et les calculs réels restent à effectuer. Les sources exactes du développement précédent de couplage FEM/SEM n'ont pas pu être récupérées ; ce noyau est une réimplémentation limitée à la barre, pas une reprise à l'identique.
