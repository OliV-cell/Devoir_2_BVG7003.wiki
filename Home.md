# Wiki — Documentation étape par étape et dépannage du pipeline NGS/GBS

Ce document décrit en détail le fonctionnement de chaque étape de `Script/Pipeline.sh`, les fichiers d'entrée et de sortie, les avertissements normaux à connaître ainsi que les erreurs fréquentes et leurs solutions.

---

## Table des matières
1. [Initialisation, environnement et gestion des chemins](#0-initialisation-environnement-et-gestion-des-chemins)
2. [Étape 1 — Contrôle de qualité des lectures brutes (`FastQC`)](#étape-1--contrôle-de-qualité-des-lectures-brutes-fastqc)
3. [Étape 2 — Démultiplexage des codes-barres (`Sabre`)](#étape-2--démultiplexage-des-codes-barres-sabre)
4. [Étape 3 — Coupure des adaptateurs et filtrage (`Cutadapt`)](#étape-3--coupure-des-adaptateurs-et-filtrage-cutadapt)
5. [Étape 4 — Contrôle de qualité après découpage (`FastQC`)](#étape-4--contrôle-de-qualité-après-découpage-fastqc)
6. [Étape 5 — Indexation du génome et alignement (`BWA`)](#étape-5--indexation-du-génome-et-alignement-bwa)
7. [Étape 6 — Conversion SAM → BAM, tri et indexation (`SAMtools`)](#étape-6--conversion-sam--bam-tri-et-indexation-samtools)
8. [Étape 7 — Appel de variants (`BCFtools`)](#étape-7--appel-de-variants-bcftools)
9. [Étape 8 — Annotation fonctionnelle des variants (`SnpEff` — Bonus)](#étape-8--annotation-fonctionnelle-des-variants-snpeff--bonus)
10. [Guide rapide de dépannage](#guide-rapide-de-dépannage)

---

## 0. Initialisation, environnement et gestion des chemins

### Actions réalisées
- **Mode strict (`set -euo pipefail`)** : interrompt immédiatement le script si une commande échoue (`-e`), si une variable est non définie (`-u`) ou si une commande échoue dans un pipe (`-o pipefail`). Cela évite de propager des fichiers corrompus aux étapes suivantes.
- **Activation de Conda** : `eval "$(conda shell.bash hook)"` puis `conda activate devoir_2` chargent les outils bioinformatiques installés dans l'environnement `devoir_2`.
- **Allocation automatique des CPU** : détecte le nombre total de cœurs (`nproc` sur Linux, `sysctl -n hw.ncpu` sur macOS, `$NUMBER_OF_PROCESSORS` sur Windows) et alloue la moitié (`NB_CPU / 2`, minimum `1`).
- **Résolution des chemins relatifs (`abs_path`)** : convertit les 4 arguments passés en ligne de commande (`FASTQ`, `REF`, `BARCODES`, `SABRE`) en chemins absolus afin que le script fonctionne peu importe le dossier depuis lequel il est lancé.
- **Séparation des sorties à la racine du projet (hors de `Script/`)** :
  - `output/` : fichiers intermédiaires (`demux/`, `trimmed/`, `sam/`, `bam/`, `unknown.fq`, `variants.bcf`).
  - `results/` : résultats finaux importants (`fastqc_raw/`, `fastqc_trimmed/`, `variants.vcf`, `variants.ann.vcf`, `snpeff.html`).

### Erreurs fréquentes et solutions
| Erreur / Symptôme | Cause probable | Solution |
|---|---|---|
| `CondaError: Run 'conda init' before 'conda activate'` | `conda activate` appelé dans un sous-shell Bash sans charger le hook Conda. | Garder `eval "$(conda shell.bash hook)"` juste avant `conda activate devoir_2`. |
| `EnvironmentNameNotFound: Could not find conda environment: devoir_2` | L'environnement Conda n'a pas encore été créé ou porte un autre nom. | Vérifier avec `conda env list` et suivre `Tools/Tools_installation.md`. |
| `$1: unbound variable` (ou `$2`, `$3`, `$4`) | Un des 4 arguments obligatoires n'a pas été fourni au lancement. | Lancer : `./Script/Pipeline.sh <reads.fq.gz> <ref.fa> <barcodes.txt> <sabre>`. |
| `Permission denied` lors de `./Script/Pipeline.sh` | Le script n'a pas la permission d'exécution. | Exécuter `chmod +x Script/Pipeline.sh` ou lancer avec `bash Script/Pipeline.sh ...`. |

---

## Étape 1 — Contrôle de qualité des lectures brutes (`FastQC`)

### Action réalisée
```bash
fastqc -t "$CPU" --outdir "${QC_RAW_DIR}" "$FASTQ"
```
- Analyse la qualité des bases (score Phred), le contenu en GC, la présence d'adaptateurs et les séquences surreprésentées sur le fichier FASTQ brut.
- **Sorties** : rapports HTML et archives ZIP dans `results/fastqc_raw/`.

### Avertissements normaux (données GBS)
- **« Per base sequence content » (FAIL/WARN en début de lecture)** : **normal en GBS**, car toutes les lectures commencent par le code-barres suivi du site de coupure de l'enzyme de restriction.
- **« Sequence Duplication Levels » élevé** : **normal en GBS**, les lectures issues d'un même locus de restriction partagent naturellement les mêmes coordonnées de départ (c'est pourquoi aucune étape de déduplication PCR n'est appliquée).
- **« Adapter Content » élevé** : attendu avant l'étape 3 (`Cutadapt`).

### Erreurs fréquentes et solutions
- `fastqc: error: unrecognized arguments: -o ...` : certaines versions récentes (FastQC v0.13+) n'acceptent pas l'option courte `-o` après les fichiers. Toujours utiliser `--outdir <dossier>` **avant** les fichiers d'entrée.
- `Failed to process file ...` : fichier FASTQ manquant, vide ou archive `.gz` corrompue. Vérifier le fichier avec `gzip -t <reads.fq.gz>`.

---

## Étape 2 — Démultiplexage des codes-barres (`Sabre`)

### Action réalisée
```bash
(
    cd "${DEMUX_DIR}"
    "$SABRE" se -f "$FASTQ" -b "$BARCODES" -u "${OUTPUT_DIR}/unknown.fq"
)
```
- Sépare les lectures multiplexées du fichier FASTQ brut en un fichier `.fq` par échantillon selon la table des codes-barres (`BARCODES`) et retire automatiquement le code-barres en 5'.
- L'exécution dans un sous-shell `(cd "${DEMUX_DIR}" ...)` garantit que tous les fichiers `.fq` générés par `sabre` soient rangés proprement dans `output/demux/`.
- **Sorties** : `output/demux/<echantillon>.fq` et `output/unknown.fq` (lectures sans code-barres reconnu).

### Avertissements normaux
- Un fichier `unknown.fq` volumineux peut indiquer la présence de lectures sans code-barres valide, de dimères d'adaptateurs ou de lectures contenant des erreurs de séquençage dans le code-barres (Sabre n'autorise aucun mésappariement par défaut).

### Erreurs fréquentes et solutions
- `PackagesNotFoundInChannelsError: sabre` (Mac Apple Silicon `osx-arm64`) : `sabre` n'est pas compilé pour `osx-arm64` sur Bioconda. Compiler Sabre depuis les sources (`Tools/Tools_installation.md`) et passer son chemin (`Tools/sabre/sabre`) en 4e argument.
- `sabre: command not found` ou `Permission denied` : vérifier que le binaire `sabre` existe, est exécutable (`chmod +x Tools/sabre/sabre`) et que le 4e argument pointe vers le bon fichier.
- **0 fichier `.fq` créé ou fichiers vides** : vérifier le format du fichier de codes-barres (deux colonnes séparées par une tabulation ou un espace : `<SEQUENCE_BARCODE> <NOM_FICHIER.fq>`, sans en-tête et sans retours chariot Windows `\r\n`).

---

## Étape 3 — Coupure des adaptateurs et filtrage (`Cutadapt`)

### Action réalisée
```bash
for file in "${DEMUX_DIR}"/*.fq; do
    sample="$(basename "$file" .fq)"
    cutadapt -j "$CPU" -a "$ADAPTER" -q 20 -m 50 -o "${TRIMMED_DIR}/${sample}.fastq" "$file"
done
```
- Pour chaque échantillon démultiplexé :
  - `-a AGATCGGAA` : coupe la séquence d'adaptateur en 3'.
  - `-q 20` : rogne les bases de faible qualité (Phred < 20) en extrémité 3'.
  - `-m 50` : élimine les lectures devenues plus courtes que 50 pb après découpage.
  - `-j "$CPU"` : parallélise le traitement sur les cœurs alloués.
- **Sorties** : `output/trimmed/<echantillon>.fastq`.

### Avertissements normaux
- `One or more of your adapter sequences may be incomplete` : avertissement fréquent avec un préfixe d'adaptateur court (`AGATCGGAA`), sans impact bloquant.

### Erreurs fréquentes et solutions
- `*.fq: No such file or directory` : aucun fichier `.fq` n'a été trouvé dans `output/demux/` (l'étape 2 a échoué ou produit 0 fichier).
- **Trop de lectures rejetées** : si la majorité des lectures sont filtrées, vérifier la séquence de `ADAPTER` (ligne 47) ou assouplir `-m 50` / `-q 20` selon la longueur initiale des lectures observée dans FastQC.

---

## Étape 4 — Contrôle de qualité après découpage (`FastQC`)

### Action réalisée
```bash
fastqc -t "$CPU" --outdir "${QC_TRIM_DIR}" "${TRIMMED_DIR}"/*.fastq
```
- Génère un rapport FastQC pour chaque échantillon après nettoyage afin de confirmer la disparition des adaptateurs et l'amélioration de la qualité des bases en 3'.
- **Sorties** : `results/fastqc_trimmed/*_fastqc.html` et `*_fastqc.zip`.

### Avertissements normaux
- **« Sequence Length Distribution » (WARN)** : **normal après `Cutadapt`**, car les lectures ont désormais des longueurs variables (entre 50 pb et la longueur maximale d'origine).

### Erreurs fréquentes et solutions
- Mêmes vérifications qu'à l'étape 1 (`--outdir` avant les fichiers, fichiers non vides dans `output/trimmed/`).

---

## Étape 5 — Indexation du génome et alignement (`BWA`)

### Action réalisée
```bash
if [[ ! -f "${REF}.bwt" ]]; then
    bwa index "$REF"
fi

for file in "${TRIMMED_DIR}"/*.fastq; do
    sample="$(basename "$file" .fastq)"
    bwa mem -t "$CPU" "$REF" "$file" > "${SAM_DIR}/${sample}.sam"
done
```
- **Indexation (`bwa index`)** : génère les fichiers d'index (`.amb`, `.ann`, `.bwt`, `.pac`, `.sa`) à côté du génome de référence, **uniquement s'ils n'existent pas déjà**.
- **Alignement (`bwa mem`)** : aligne chaque échantillon `.fastq` sur le génome de référence en utilisant `$CPU` threads.
- **Sorties** : `output/sam/<echantillon>.sam`.

### Avertissements normaux
- **Temps d'exécution de `bwa index`** : l'indexation d'un génome complet comme *Glycine max* (~1 Go) prend **10 à 15 minutes** la première fois. Le terminal peut sembler figé pendant la construction du tableau BWT — c'est normal. Les exécutions suivantes sautent automatiquement cette étape si `${REF}.bwt` existe.
- Les messages `[M::bwa_idx_load_from_disk]` et `[M::mem_process_seqs]` s'affichent sur `stderr` : ce sont des journaux d'avancement normaux, pas des erreurs.

### Erreurs fréquentes et solutions
- `fail to locate the index files` : un ancien `bwa index` a été interrompu en cours de route, laissant un `.bwt` incomplet. Supprimer les fichiers `${REF}.{amb,ann,bwt,pac,sa}` et relancer.
- `Permission denied` lors de `bwa index` : le dossier contenant `$REF` est en lecture seule. Copier ou créer un lien vers `$REF` dans un dossier où vous avez les droits d'écriture.

---

## Étape 6 — Conversion SAM → BAM, tri et indexation (`SAMtools`)

### Action réalisée
```bash
for file in "${SAM_DIR}"/*.sam; do
    sample="$(basename "$file" .sam)"
    samtools view -@ "$CPU" -bS "$file" -o "${BAM_DIR}/${sample}.bam"
    samtools sort -@ "$CPU" "${BAM_DIR}/${sample}.bam" -o "${BAM_DIR}/${sample}.sort.bam"
    samtools index "${BAM_DIR}/${sample}.sort.bam"
done
```
- `samtools view -bS` : convertit le fichier texte `.sam` en format binaire compressé `.bam`.
- `samtools sort` : trie les alignements par coordonnées génomiques (requis par `bcftools`).
- `samtools index` : crée l'index `.sort.bam.bai` pour l'accès rapide aux régions génomiques.
- **Sorties** : `output/bam/<echantillon>.bam`, `.sort.bam` et `.sort.bam.bai`.

### Avertissements normaux
- `[bam_sort_core] merging from X files...` : message normal lorsque `samtools sort` utilise des fichiers temporaires sur disque.

### Erreurs fréquentes et solutions
- `Failed to open file ...bam : Exec format error` : le fichier `.bam` est corrompu (cela arrive notamment si `samtools view` a été lancé via `conda run ... > file.bam`, qui altère les flux binaires). Toujours utiliser l'option `-o` directement dans l'environnement activé.
- `samtools index: failed to create index` : le fichier BAM n'est pas trié par coordonnées ou est tronqué (vérifier l'espace disque disponible).
- **Vérifier le taux d'alignement** : `samtools flagstat output/bam/<echantillon>.sort.bam`.

---

## Étape 7 — Appel de variants (`BCFtools`)

### Action réalisée
```bash
bcftools mpileup -Ob -f "$REF" -o "${OUTPUT_DIR}/variants.bcf" "${BAM_DIR}"/*.sort.bam
bcftools call -mv -Ov -o "${RESULTS_DIR}/variants.vcf" "${OUTPUT_DIR}/variants.bcf"
```
- `bcftools mpileup -Ob` : calcule les vraisemblances de génotypes à chaque position couverte sur l'ensemble des échantillons `.sort.bam` et produit un fichier binaire `output/variants.bcf`.
- `bcftools call -mv -Ov` : applique le modèle multi-allélique (`-m`) et ne conserve que les sites polymorphes (`-v`, SNPs et indels) au format texte VCF (`-Ov`).
- **Sorties** : `output/variants.bcf` (intermédiaire) et **`results/variants.vcf`** (résultat principal).

### Avertissements normaux
- `[mpileup] 48 samples in 48 input files` : confirme que tous les échantillons ont bien été pris en compte conjointement.
- `Note: none of --samples-file, --ploidy or --ploidy-file given, assuming all sites are diploid` : avertissement normal (le soja *Glycine max* est diploïde).
- `[W::fai_build3_core]` ou création automatique de `${REF}.fai` : normal si le fichier `.fai` du génome de référence n'existait pas encore.

### Erreurs fréquentes et solutions
- `variants.vcf` vide (uniquement des lignes d'en-tête `#`) :
  - Vérifier le taux d'alignement (`samtools flagstat`) : si 0 % des lectures sont alignées, le génome de référence ne correspond pas à l'organisme séquencé.
  - Vérifier que les fichiers `.sort.bam` ne sont pas vides.
- `Could not read reference sequence` : vérifier que `$REF` correspond exactement au même fichier FASTA que celui utilisé à l'étape 5 (`bwa mem`).

---

## Étape 8 — Annotation fonctionnelle des variants (`SnpEff` — Bonus)

### Action réalisée
```bash
snpEff download "$SNPEFF_DB"
snpEff -stats "${RESULTS_DIR}/snpeff.html" "$SNPEFF_DB" "${RESULTS_DIR}/variants.vcf" > "${RESULTS_DIR}/variants.ann.vcf"
```
- Télécharge la base d'annotation génomique définie par `SNPEFF_DB` (`Glycine_max`) si elle n'est pas déjà présente en local.
- Annote chaque variant de `results/variants.vcf` avec son effet prédit (ex. synonyme, faux-sens, intergénique, codon stop) et génère un rapport statistique HTML.
- **Sorties** : **`results/variants.ann.vcf`** et **`results/snpeff.html`**.

### Avertissements normaux
- Le téléchargement initial de la base `Glycine_max` peut prendre quelques minutes et nécessite une connexion Internet.

### Erreurs fréquentes et solutions
- `ERROR_CHROMOSOME_NOT_FOUND` dans `variants.ann.vcf` ou le rapport HTML : les noms de chromosomes dans le génome de référence (ex. `Chr01` dans Phytozome) ne correspondent pas à ceux de la base SnpEff (ex. `1` dans Ensembl Plants `Glycine_max`). Vérifier les noms dans le VCF (`grep -v '^#' results/variants.vcf | cut -f1 | sort -u`) et choisir la base SnpEff correspondante avec `snpEff databases | grep -i glycine`.
- `java.lang.OutOfMemoryError: Java heap space` : augmenter la mémoire allouée à la JVM en ajoutant `-Xmx4g` (`snpEff -Xmx4g ...`).
- `snpEff: command not found` : selon la version installée via Conda, la commande peut être en minuscules (`snpeff`). Vérifier avec `which snpEff snpeff`.

---

## Guide rapide de dépannage

1. **Enregistrer un journal complet (log) de l'exécution** pour diagnostiquer précisément une erreur :
   ```bash
   ./Script/Pipeline.sh input_data/GBS_data/FC20150701_1.fq.gz <ref.fa> input_data/GBS_data/FC20150701_1.txt Tools/sabre/sabre 2>&1 | tee pipeline.log
   ```
2. **Vérifier l'environnement et les outils installés** :
   ```bash
   conda activate devoir_2
   which fastqc cutadapt bwa samtools bcftools snpEff
   ```
3. **Vérifier les résultats générés** :
   ```bash
   ls -lh results/
   grep -v '^#' results/variants.vcf | wc -l   # Nombre total de variants appelés
   ```

