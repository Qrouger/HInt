# <img width="240" height="240" alt="HInt_logo" src="https://github.com/user-attachments/assets/0d85a047-f02c-4819-9bc2-b51ca8bf0aba" />
# HInt
HInt accelerates AlphaFold by optimizing computations and parallelizing structure prediction. It is a scalable pipeline for high-throughput identification of homologous proteins and interologues—proteins that maintain functional interactions.  HInt enables the discovery of conserved interaction networks that may remain undetected using sequence or structural similarity alone.

# 1. Installation

## 1.1. HInt
Conda or Mamba must be installed on your system and must not be activated before running the installation.
```bash
wget https://raw.githubusercontent.com/Qrouger/HInt/HInt-slurm/Install_HInt.sh
CONDA_DIR=<directory of the conda environments> bash Install_HInt.sh
```
`CONDA_DIR` receives the conda environments and caches (`$CONDA_DIR/envs`, `$CONDA_DIR/pkgs`, pip cache). On a cluster, put it on a large file system (e.g. `$WORK` on Jean Zay), not in a small `$HOME`.

## 1.2. DeepLoc2 (Eukaryote)

Download the DeepLoc 2.0 package from: https://services.healthtech.dtu.dk/services/DeepLoc-2.0/

```bash
conda activate HInt
tar -xvzf deeploc-*.tar.gz
cd  deeploc2_package
pip install . torch==2.6.0
pip install triton==3.1.0 nvidia-cudnn-cu12==9.26.0.51
```

## 1.3. SignalP5

Download the SignalP5 package from: [https://services.healthtech.dtu.dk/services/SignalP-5.0/9-Downloads.php](https://services.healthtech.dtu.dk/cgi-bin/sw_request?software=signalp&version=5.0&packageversion=5.0b&platform=Linux)<br>

```bash
conda activate HInt
tar -xvzf signalp-5.0b.Linux.tar.gz
SIGNALP_DIR=$(pwd)/signalp-5.0b

cat > $CONDA_PREFIX/bin/signalp <<EOF
#!/bin/bash
export LD_LIBRARY_PATH=$SIGNALP_DIR/lib\${LD_LIBRARY_PATH:+:\$LD_LIBRARY_PATH}
exec -a signalp $SIGNALP_DIR/bin/signalp "\$@"
EOF

chmod +x $CONDA_PREFIX/bin/signalp
signalp -version
```
The `signalp` launcher of the HInt environment runs SignalP with its libraries, no root access is needed. Keep the `signalp-5.0b` directory.

## 1.4. CCP4

Download the ccp4 package from: https://www.ccp4.ac.uk/download/#os=linux

Take the complete Linux package (`ccp4-9.0.0xx-...-linux64.tar.gz`), not the graphical setup manager.

```bash
tar -xzf ccp4-9*linux64*.tar.gz
cd ccp4-9
./BINARY.setup
```
Then set `Path_ccp4` in HInt.txt to this `ccp4-9` directory (HInt uses `pisa` and `sc` through `bin/ccp4.setup-sh`).
<br>

# 2. Download databases (~1.5 TB)
For optimal performance, store MMseqs2 database and MSAs on SSD storage rather than HDDs.<br>

```bash
conda activate HInt
wget https://raw.githubusercontent.com/Qrouger/HInt/HInt-slurm/setup_databases.sh
chmod +x setup_databases.sh 
GPU=1 ./setup_databases.sh <DB_DIR>
```

# 3. Input parameters
## 3.1. Setup HInt.txt <br>
You need to download or copy HInt.txt file example. <br>
### *A priori* information

- **Signal_peptide** : Filter proteins based on the presence of a predicted signal peptide (Options : Yes, No or None).<br>

- **DeepLoc** : Cellular localisation(s) of the protein. Multiple localizations can be specified, separated by commas. All proteins predicted to localize to one of these compartments will be used.<br>
  - Eukaryotes : Cytoplasm, Nucleus, Extracellular, Cell membrane, Mitochondrion, Plastid, Endoplasmic reticulum, Lysosome/Vacuole, Golgi apparatus, Peroxisome.
  - Prokaryotes : Cell wall & surface, Extracellular, Cytoplasmic, Cytoplasmic Membrane, Outer Membrane, Periplasmic.

- **Max_protein_length** : Maximum length of the protein you search (integer). <br>

- **Min_protein_length** : Minimum length of the protein you search (integer), default set on 20 aa. <br>

- **AlphaFold** : AlphaFold version (Options : 2 or 3). <br>

- **Homo-oligomer** : Known homo-oligomerization state of the target protein (integer : 1 to 20), default set to 1 (monomer). <br>

- **Interact_with** : Names of proteins expected to interact with the query protein (Uniprot ID or protein fasta name).

<details>
<summary>Advanced Interact_with usage and examples </summary>

One bait :
```
Interact_with : UniprotID1
```

Region of a bait :
```
Interact_with : UniprotID1(20-200)
```

Multiple baits : # The first protein must correspond to the primary bait. For now, you can specify a maximum of three different baits
```
Interact_with : UniprotID1, UniprotID2 
```

Multimer bait : # Create a unique bait with multiple proteins
```
Interact_with : [Uniprot1, Uniprot2]
```

And you can mixed up all of theses examples ! <br>
 <br>
⚠️ **Warning** <br>
HInt currently does not support multiple regions for bait proteins.
</details>

- **Organism** : Organism of interest for SignalP5 and DeepLoc (arch, gram+, gram-, euk or None). Enables signal peptide prediction and cleavage. <br>

- **Custom_interactions** : File of the interactions to model, instead of a screen against baits (it must not be used with Interact_with). One interaction per line, proteins separated by `;` (no comma). The DeepLoc, signal peptide and length filters are disabled.

<details>
<summary>Custom interactions file example</summary>

```
P18004;P15069
P15069(20-200);P33790
P33790:2
P18004;P15069;P33790
```
`PROT(20-200)` models a region, `PROT:2` a homo-dimer. Each interaction gets an iQ_score (two proteins) or hiQ_score.
</details>

<br>

>[!TIP]
>If you don’t know the information or want to skip it, you can leave this field blank.

<br>

### Paths

- **Path_Database** : Path to the HInt database (string).

- **Path_ccp4** : Path of CCP4 package (string). Default set on /opt/xtal/ccp4-9.

- **Path_Uniprot_ID** : Path to the protein sequence file (string).

- **Path_Pickle_Feature** : Path where MSA and pkl files will be saved (string).

- **Path_Structures** : Directory where the models are saved (string, optional, `HInt-slurm` only). The `result_*` directories of the screen directory become links to `Path_Structures/result_*`. By default the models are saved in the screen directory. Environment variables can be used, e.g. `$SCRATCH/HInt_models`.

<br>

## 3.2. Setup protein file
The protein file must contain all UniProt IDs and/or all sequences in FASTA format for both preys and baits. <br>
This can be an NCBI protein FASTA file, a standard FASTA file, UniProt identifiers, or a combination of these formats. <br>

>[!TIP]
>The use of UniprotIDs is recommended for pipeline speed.

<details>
<summary>Protein file examples</summary>
<br>
  
**Example 1**  <br>
```
A0ABD7FQG0,P18004,P15069,P33790
```

**Example 2**  <br>
```
>A0ABD7FQG0
MSGDENKLKKYRFPETLTNQSRWFGLPLDELIPAAICIGWGITTSKYLFGIGAAVLVYFGIKKLKKGRGSSWLRDLIYWYMPTALLRGIFHNVPDSCFRQWIK
>P18004
MNNPLEAVTQAVNSLVTALKLPDESAKANEVLGEMSFPQFSRLLPYRDYNQESGLFMNDTTMGFMLEAIPINGANESIVEALDHMLRTKLPRGIPLCIHLMSSQLVGDRIEYGLREFSWSGEQAERFNAITRAYYMKAAATQFPLPEGMNLPLTLRHYRVFISYCSPSKKKSRADILEMENLVKIIRASLQGASITTQTVDAQAFIDIVGEMINHNPDSLYPKRRQLDPYSDLNYQCVEDSFDLKVRADYLTLGLRENGRNSTARILNFHLARNPEIAFLWNMADNYSNLLNPELSISCPFILTLTLVVEDQVKTHSEANLKYMDLEKKSKTSYAKWFPSVEKEAKEWGELRQRLGSGQSSVVSYFLNITAFCKDNNETALEVEQDILNSFRKNGFELISPRFNHMRNFLTCLPFMAGKGLFKQLKEAGVVQRAESFNVANLMPLVADNPLTPAGLLAPTYRNQLAFIDIFFRGMNNTNYNMAVCGTSGAGKTGLIQPLIRSVLDSGGFAVVFDMGDGYKSLCENMGGVYLDGETLRFNPFANITDIDQSAERVRDQLSVMASPNGNLDEVHEGLLLQAVRASWLAKENRARIDDVVDFLKNASDSEQYAESPTIRSRLDEMIVLLDQYTANGTYGQYFNSDEPSLRDDAKMVVLELGGLEDRPSLLVAVMFSLIIYIENRMYRTPRNLKKLNVIDEGWRLLDFKNHKVGEFIEKGYRTARRHTGAYITITQNIVDFDSDKASSAARAAWGNSSYKIILKQSAKEFAKYNQLYPDQFLPLQRDMIGKFGAAKDQWFSSFLLQVENHSSWHRLFVDPLSRAMYSSDGPDFEFVQQKRKEGLSIHEAVWQLAWKKSGPEMASLEAWLEEHEKYRSVA
>P15069
MMPRIKPLLVLCAALLTVTPAASADVNSDMNQFFNKLGFASNTTQPGVWQGQAAGYAYGGSLYARTQVKNVQLISMTLPDINAGCGGIDAYLGSFSFINGEQLQRFVKQIMSNAAGYFFDLALQTTVPEIKTAKDFLQKMASDINSMNLSSCQAAQGIIGGLFPRTQVSQQKVCQDIAGESNIFADWAASRQGCTVGGKSDSVRDKASDKDKERVTKNINIMWNALSKNRMFDGNKELKEFVMTLTGSLVFGPNGEITPLSARTTDRSIIRAMMEGGTAKISHCNDSDKCLKVVADTPVTISRDNALKSQITKLLASIQNKAVSDTPLDDKEKGFISSTTIPVFKYLVDPQMLGVSNSMIYQLTDYIGYDILLQYIQELIQQARAMVATGNYDEAVIGHINDNMNDATRQIAAFQSQVQVQQDALLVVDRQMSYMRQQLSARMLSRYQNNYHFGGSTL
>P33790
MNEVYVIAGGEWLRNNLNAIAAFMGTWTWDSIEKIALTLSVLAVAVMWVQRHNVMDLLGWVAVFVLISLLVNVRTSVQIIDNSDLVKVHRVDNVPVGLAMPLSLTTRIGHAMVASYEMIFTQPDSVTYSKTGMLFGANLIVKSTDFLSRNPEIINLFQDYVQNCVLGDIYLNHKYTLEDLMASADPYTLIFSRPSPLRGVYDNNNNFITCKDASVTLKDRLNLDTKTGGKTWHYYVQQIFGGRPDPDLLFRQLVSDSYSYFYGSSQSASQIMRQNVTMNALKEGITSNAARNGDTASLVSLATTSSMEKQRLAHVSIGHVTMRNLPMVQTILTGIAIGIFPLLILAAVFNKLTLSVLKGYVFALMWLQTWPLLYAILNSAMTFYAKQNGAPVVLSELSQIQLKYSNLASTAGYLSAMIPPLSWMMVKGLGAGFSSVYSHFASSSISPTASAAGSVVDGNYSYGNMQTENVNGFSWSTNSTTSFGQMMYQTGSGATATQTRDGNMVMDASGAMSRLPVGINATRQIAAAQQEMAREASNRAESALHGFSSSIASAWNTLSQFGSNRGSSDSVTGGADSTMSAQDSMMASRMRSAVESYAKAHNISNEQATRELASRSTNASLGLYGDAYAKGHLGISVLGNGGGVGLQAGAKASIDGSDLDSHEASSGSRASHDARHDIDARATQDFKEASDYFTSRKVSESGSHTDNNADSRVDQLSAALNSAKQSYDQYTTNMTRSHEYAEMASRTESMSGQMSEDLSQQFAQYVMKNAPQDVEAILTNTSSPEIAERRRAMAWSFVQEQVQPGVDNTWRESRRDIGKGMESVPSGGGSQDIIADHQGHQAIIEQRTQDSNIRNDVKHQVDNMVTEYRGNIGDTQNSIRGEENIVKGQYSELQNHHKTEALTQNNKYNEEKLAQERIPGADSPKELLEKAKSYQHKE
```

**Example 3**  <br>
```
A0ABD7FQG0,P18004
>P15069
MMPRIKPLLVLCAALLTVTPAASADVNSDMNQFFNKLGFASNTTQPGVWQGQAAGYAYGGSLYARTQVKNVQLISMTLPDINAGCGGIDAYLGSFSFINGEQLQRFVKQIMSNAAGYFFDLALQTTVPEIKTAKDFLQKMASDINSMNLSSCQAAQGIIGGLFPRTQVSQQKVCQDIAGESNIFADWAASRQGCTVGGKSDSVRDKASDKDKERVTKNINIMWNALSKNRMFDGNKELKEFVMTLTGSLVFGPNGEITPLSARTTDRSIIRAMMEGGTAKISHCNDSDKCLKVVADTPVTISRDNALKSQITKLLASIQNKAVSDTPLDDKEKGFISSTTIPVFKYLVDPQMLGVSNSMIYQLTDYIGYDILLQYIQELIQQARAMVATGNYDEAVIGHINDNMNDATRQIAAFQSQVQVQQDALLVVDRQMSYMRQQLSARMLSRYQNNYHFGGSTL
>P33790
MNEVYVIAGGEWLRNNLNAIAAFMGTWTWDSIEKIALTLSVLAVAVMWVQRHNVMDLLGWVAVFVLISLLVNVRTSVQIIDNSDLVKVHRVDNVPVGLAMPLSLTTRIGHAMVASYEMIFTQPDSVTYSKTGMLFGANLIVKSTDFLSRNPEIINLFQDYVQNCVLGDIYLNHKYTLEDLMASADPYTLIFSRPSPLRGVYDNNNNFITCKDASVTLKDRLNLDTKTGGKTWHYYVQQIFGGRPDPDLLFRQLVSDSYSYFYGSSQSASQIMRQNVTMNALKEGITSNAARNGDTASLVSLATTSSMEKQRLAHVSIGHVTMRNLPMVQTILTGIAIGIFPLLILAAVFNKLTLSVLKGYVFALMWLQTWPLLYAILNSAMTFYAKQNGAPVVLSELSQIQLKYSNLASTAGYLSAMIPPLSWMMVKGLGAGFSSVYSHFASSSISPTASAAGSVVDGNYSYGNMQTENVNGFSWSTNSTTSFGQMMYQTGSGATATQTRDGNMVMDASGAMSRLPVGINATRQIAAAQQEMAREASNRAESALHGFSSSIASAWNTLSQFGSNRGSSDSVTGGADSTMSAQDSMMASRMRSAVESYAKAHNISNEQATRELASRSTNASLGLYGDAYAKGHLGISVLGNGGGVGLQAGAKASIDGSDLDSHEASSGSRASHDARHDIDARATQDFKEASDYFTSRKVSESGSHTDNNADSRVDQLSAALNSAKQSYDQYTTNMTRSHEYAEMASRTESMSGQMSEDLSQQFAQYVMKNAPQDVEAILTNTSSPEIAERRRAMAWSFVQEQVQPGVDNTWRESRRDIGKGMESVPSGGGSQDIIADHQGHQAIIEQRTQDSNIRNDVKHQVDNMVTEYRGNIGDTQNSIRGEENIVKGQYSELQNHHKTEALTQNNKYNEEKLAQERIPGADSPKELLEKAKSYQHKE
```

<br>
</details>

<br>

# 4. Run HInt
You need to be in the directory containing the HInt.txt file and activate the HInt Conda environment.

```bash
HInt --cpu <Integer> --gpu <Integer(s)> --multi_job_per_gpu <Boolean> --send_to_database <All,Negative,None>
```
<details>
<summary>Flag descriptions </summary>

```yaml
# Number of CPUs available for computation. Enables CPU parallelization. By default, set to half of the available CPUs.
  --cpu : Integer

# Index(es) of GPU(s) you want to use. Declare multiple GPU allows GPU parallelisation. By default set on GPU 0. 
  --gpu : Integer(s)
  
# Allows multiple jobs to run on a single GPU, reducing time of modeling. By default set on True. 
  --multi_job_per_gpu : Boolean

# Allows to sending interaction generated in a public database (https://qsproteome.org/). All PPI, only negative PPI or none. By default set on None.
  --send_to_database : All, Negative or None.

# Score all models of each interaction and make a mean score. By default set on False.
  --multi_scoring : Boolean
```
</details>

## 4.1. Run HInt on an HPC cluster (Slurm)

`HInt-slurm` splits the pipeline into Slurm jobs. Run it on a login node, from the directory containing HInt.txt, with the HInt environment activated. The screen directory, the databases, `Path_Pickle_Feature` and `Path_Structures` must be on a file system shared by all the nodes.

```bash
HInt-slurm submit --partition <partition> --account <account> --gpu_vram <GiB>
HInt-slurm submit --cluster jean-zay --jz_project <project> --jz_gpu a100
```

Only the missing steps are run: `HInt-slurm submit` checks the input proteins against `log_file/save_dict.pkl` and `Path_Pickle_Feature` (after the length, DeepLoc and signal peptide filters already known).

| Stage | Where | Work |
|---|---|---|
| fetch | `HInt-slurm submit`, on the login node | UniProt sequences (the login node has internet access) |
| prepare | 1 job, GPU only if DeepLoc or SignalP have to run | DeepLoc, SignalP, filters, job list of the first round |
| afdb | 1 job, only when MSAs are missing and compute nodes are offline | MSAs of the AlphaFold database |
| msa | 1 GPU job, only when MSAs are missing | MSAs with MMseqs2-GPU (`colabfold_search`) on all proteins at once |
| features | 1 job (local species database) or a job array | AlphaFold feature pkl files |
| predict | job array per round, submitted once the job list of the round is known | 3D models, packed on the GPUs of each task by predicted VRAM |
| score | 1 CPU job per round | Scoring, then submission of the next round, final results after the last round |

A round is one bait of `Interact_with` (in the given order: the next bait is only modeled with the preys validated with the previous one, as with `HInt`), the homo-oligomer modeling or the custom interactions. The predict and score jobs of a round are submitted by `prepare` (first round) or by the score job of the previous round, once the number of models is known: one task per 100 models (`--jobs_per_task`), the models spread equally, and 1 GPU per 25 models of a task up to 4 (`--gpus_per_task`): less than 25 models -> 1 GPU, less than 50 -> 2, less than 75 -> 3, otherwise 4. A round without model to compute only gets its score job.

<details>
<summary>HInt-slurm options </summary>

```yaml
# Cluster
  --cluster : generic or jean-zay (IDRIS profile, with --jz_project and --jz_gpu a100|h100|v100)
  --offline_compute, --internet_partition : compute nodes without internet access, partition used for the steps that need it

# Slurm
  --partition / --gpu_partition / --cpu_partition : partition of all jobs, GPU jobs, CPU jobs
  --account, --qos : Slurm account and QOS
  --gpu_type : GPU type in --gres (gpu:<type>:N), e.g. a100
  --sbatch_extra : extra #SBATCH line, repeatable, e.g. --sbatch_extra="--constraint=a100"
  --setup : shell line run in each job before HInt, repeatable, e.g. --setup "module load cuda/12.4"
  --conda_env : conda environment activated in each job (default: the current one), --no_conda to disable
  --max_parallel : maximum number of array tasks running at the same time
  --dry_run : write the scripts of the first jobs in slurm_scripts/ without submitting them

# Work distribution
  --jobs_per_task : maximum models (PPI) per predict task, one task per jobs_per_task models (default: 100)
  --gpus_per_task : GPUs of a full predict task, fewer for fewer models (default: 1, Jean Zay: 4)
  --msa_gpus : GPUs of the msa job (default: 3)
  --features_tasks : array tasks for pkl files (default: 10, one job when Path_Database contains uniref30_2302_species.sqlite)
  --<stage>_cpus, --<stage>_mem, --<stage>_time, --<stage>_partition : resources of each stage (prepare, afdb, msa, features, predict, score)
  --start_at, --start_round : resume a run from a stage (fetch, prepare, afdb, msa, features, predict) and a round

# Jean Zay setup job
  --split_setup : submit prepare, afdb, msa and features as separate jobs instead of the setup job
  --setup_partition, --setup_cpus, --setup_time : setup job (default: prepost, 16 CPUs, 4h)

# HInt
  --gpu_vram : VRAM (GiB) of the GPUs used for modeling (job lists and packing, needed when prepare runs without GPU)
  --multi_job_per_gpu, --multi_scoring, --send_to_database : same as HInt
  --max_retries : retries of a crashed AlphaFold job (default: 1)
  --no_afdb : do not download MSAs from the AlphaFold database
  --local_search_threshold : use local colabfold_search from this number of MSAs, below use the ColabFold server (default: 1)
  --jax_cache_dir : shared JAX compilation cache (default: next to Path_Database)
```
</details>

```bash
HInt-slurm status                            # progress of each stage and round
scancel $(cat log_file/slurm/job_ids.txt)    # cancel the pipeline
```

All the jobs write in `log_file/HInt.log`, each line tagged with its job (e.g. `[predict_round_0_task_3]`), with the AlphaFold outputs. The log is reset by each `HInt-slurm submit` and by the first job of the run. The Slurm outputs, the job ids and `round_<N>/failed_jobs.txt` are in `log_file/slurm/`. The results are the same files as with `HInt`. Every stage skips the work already done, so a run can be submitted again after a timeout or a crash: if a predict task did not finish, the score job stops and prints the command to resume (`--start_at predict --start_round <N>`).

### Compute nodes without internet access

Use `--offline_compute --internet_partition <partition>`: the AlphaFold database MSAs (`afdb`), the pkl files without local species database and the scoring (`--send_to_database`) run on that partition, the UniProt sequences are downloaded on the login node. Create the `pi_score` conda environment on the login node (`HInt-slurm submit` warns if it is missing), and download the DeepLoc models there (`TORCH_HOME`, `HF_HOME`). Build the local species database (`uniref30_2302_species.sqlite`, done by `setup_databases.sh`): the pkl files then do not query UniProt to pair MSAs and run in one job.

### IDRIS Jean Zay

```bash
HInt-slurm submit --cluster jean-zay --jz_project <project> --jz_gpu a100
```

The `jean-zay` profile applies the IDRIS rules:
- GPU jobs: `--constraint=a100|h100|v100-32g`, `--account=<project>@<gpu>`, `--gres=gpu:N`, 4 CPUs per GPU (48 CPUs for the msa job, MMseqs2 needs CPUs and memory), `--hint=nomultithread`, no `--mem` (memory is proportional to the CPUs), QoS `qos_gpu_<gpu>-t3` (20h) or `-t4` above 20h, `module load arch/a100` or `arch/h100`.
- Compute nodes have no internet access: the UniProt sequences are downloaded by `HInt-slurm submit` on the login node, the AlphaFold database MSAs and the scoring run on the `archive` partition (at most 10 CPUs), the other CPU steps on `prepost` (hours not deducted, 20h max), with `--account=<project>@cpu` (change it with `--jz_internet_account`).
- `prepare`, `afdb` and `features` run in one `setup` job on `prepost` (16 CPUs, 4h), which uses the GPU of the prepost node for DeepLoc. When MSAs are still missing after prepare and afdb, it submits the msa job on the GPU nodes (followed by features in the same job with the local species database) and the first round after it. `--split_setup` submits all the steps as separate jobs.
- With `--jz_gpu v100`, no msa job is submitted: MMseqs2-GPU does not run on V100, the missing MSAs are computed by the ColabFold MMseqs2 server (no GPU) in the features step on prepost. AlphaFold3 runs on V100 with the XLA attention.
- `TORCH_HOME` and `HF_HOME` are set to `$WORK/.cache/torch` and `$WORK/.cache/huggingface`: download the DeepLoc model there on a login node.
- `--gpu_vram` is set to 80 (A100/H100) or 32 (V100). Predict tasks: 5h (`--predict_time`).

Recommendations:
- Install the conda environments in `$WORK`, not in `$HOME` (3 GB quota): `CONDA_DIR=$WORK/conda bash Install_HInt.sh` on a login node (internet access through the proxy). Run `build_data` (AlphaFold3) and `setup_databases.sh` in a prepost job: they need more memory than the login nodes allow.
- Put the screen directory, the databases and `Path_Pickle_Feature` in `$WORK` (quota of 5 TB and 500k inodes per project, check with `idr_quota_project`). `$SCRATCH` is purged after 30 days without access and `$STORE` is not reachable from compute nodes.
- Keep `--predict_time` at 20h or less and lower `--jobs_per_task` if the tasks reach it. Short time limits and small tasks start sooner on the GPU queues.

<details>
<summary>Initial folder structure </summary>
  
```
HInt_screen/
  HInt.txt
  sequences.txt
```

</details>

<br>

# 5. Results

<details>
<summary>Final folder structure </summary>
  
```
HInt_screen/
  HInt.txt
  sequences.txt
  All_Final_result_HInt.csv
  result_PPI_int/
    P33790_and_P15069
    ...
  msa_feature/
    P33790.pkl
    P33790.a3m
    P33790_coverage.pdf
    P33790_feature_metadata_2026-04-03.json
    P15069.pkl
    P15069.a3m
    P15069_coverage.pdf
    P15069_feature_metadata_2026-04-03.json
    ...
  Interface_fig/
  log_file/
    HInt.log
    Summary_result_HInt.csv
    HInt_report.txt
```
</details>

## Global results description

The pipeline generates three main output files:

### All_Final_result_HInt.csv
Final curated results after filtering steps.

- **Name**: Protein identifier  
- **Localization**: Predicted subcellular localization  
- **Signal_peptide**: Signal peptide prediction (presence or not)  
- **iQ_score_vs_\<bait\>**: HInt interaction score with each bait (one column per bait)  
- **hiQ_score_\<n\>er**: Homo-oligomer score, with Homo-oligomer > 1  
- With Custom_interactions: one line per interaction, with its **iQ_score/hiQ_score**  

---

### Summary_result_HInt.csv
Summary of filtering decisions applied to each entry.

- **Name**: Protein identifier  
- **Reason_for_filtering**: Reason why the entry was filtered or flagged  

---

### HInt_report.txt
Comprehensive report of all processed entries and timings.

Includes:
- All entry information  
- Execution timings for each stage (prediction, scoring, filtering, etc.)

## PPI specific results

`<PPI>_rest_int.csv`  
Table of interface residues identified at the protein-protein interface.  
Includes interface residues identified using PAE and inter-chain distance criteria (<10 Å).

`<PPI>_ranked_0.pdb`  
Structural model of the predicted complex.  
Interface residues can be visualized by coloring the structure using the B-factor field.

# Standalone iQ-score Calculation

Compute **iQ-score** independently of the full HInt workflow..

[![GitHub](https://img.shields.io/badge/GitHub-iQ--score-black?style=for-the-badge&logo=github)](https://github.com/Qrouger/iQ-score)

<img width="480" height="480" alt="ROC_curve" src="https://github.com/user-attachments/assets/16dd98f7-b6ed-4a4c-b89f-06b79199af16" />

# HInt modelisation acceleration

Time required to predict the structures of a set of PPIs using four RTX 4500 Ada GPUs compared with the conventional pipeline.
<img width="916" height="132" alt="Screenshot from 2026-10-06 11-48-40" src="https://github.com/user-attachments/assets/ae5c4279-b95c-455c-9b08-546fa7947f8f" />

# Citations
**HInt**: interaction-based homology discovery through accelerated genome-scale AlphaFold screening
Quentin Rouger, Pierre Paillard, Manon Thomet, Emma Touquet, Gwenaël Rabut, Emmanuel Giudice, Damien F. Meyer, Kévin Macé
bioRxiv 2026.07.31.741991; doi: https://doi.org/10.64898/2026.07.31.741991
</div>
