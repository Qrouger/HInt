# <img width="240" height="240" alt="HInt_logo" src="https://github.com/user-attachments/assets/0d85a047-f02c-4819-9bc2-b51ca8bf0aba" />
# HInt
HInt accelerates AlphaFold by optimizing computations and parallelizing structure prediction. It is a scalable pipeline for high-throughput identification of homologous proteins and interologues—proteins that maintain functional interactions.  HInt enables the discovery of conserved interaction networks that may remain undetected using sequence or structural similarity alone.

# 1. Installation

## 1.1. HInt
Conda or Mamba must be installed on your system and must not be activated before running the installation.
```bash
wget https://raw.githubusercontent.com/Qrouger/HInt/main/Install_HInt.sh
bash Install_HInt.sh
```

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
tar -xvzf signalp-5.0b.Linux.tar.gz
cd signalp-5.0b/
sudo cp bin/signalp /usr/local/bin
sudo cp -r lib/* /usr/local/lib
```

## 1.4. CCP4

Download the ccp4 package from: https://www.ccp4.ac.uk/download/#os=linux

```bash
tar xvzf ccp4-9-setup.tar.gz
./ccp4-9-setup
```
<br>

# 2. Download databases (~1.5 TB)
For optimal performance, store MMseqs2 database and MSAs on SSD storage rather than HDDs.<br>

```bash
conda activate HInt
wget https://raw.githubusercontent.com/Qrouger/HInt/main/setup_databases.sh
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
The signal peptide length must be subtracted from the position of the selected region.  <br>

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

<br>

>[!TIP]
>If you don’t know the information or want to skip it, you can leave this field blank.

<br>

### Paths

- **Path_Database** : Path to the HInt database (string).

- **Path_ccp4** : Path of CCP4 package (string). Default set on /opt/xtal/ccp4-9.

>[!NOTE]
>This path is not mandatory. If not set also MMseqs2-GPU will not be used.

- **Path_Uniprot_ID** : Path to the protein sequence file (string).

- **Path_Pickle_Feature** : Path where MSA and pkl files will be saved (string).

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
```
</details>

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
- **Score**: Final HInt interaction score  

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

`<PPI>_colored_ranked_0.pdb`  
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
