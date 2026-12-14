import os
import pickle
import numpy as np
import matplotlib.pyplot as plt
import csv
import logging
import subprocess
import multiprocessing
import pynvml
import copy
import signal
import glob
import math
import random
import json
import string
import time

from collections import Counter
from pathlib import Path
from Bio import SeqIO
from concurrent.futures import ThreadPoolExecutor
from .Scoring_HInt import Score_interaction


# Configure global logger
logging.basicConfig(
    filename="./log_file/HInt.log",  # Log file name
    level=logging.INFO,  # Log level
    format="%(asctime)s - %(levelname)s - %(message)s"  # Log format
)

# Use the logger configuration from HInt.py
logger = logging.getLogger()



def Define_informations () :
    """
    Parse the HInt.txt configuration file and collect all user-defined parameters into a single dictionary.

    - Reads key : value pairs from HInt.txt (comments starting with # are ignored)
    - Verifies the presence of mandatory parameters
    - Assigns default values to optional or empty parameters
    - Normalizes paths (removes trailing '/')
    - Parses interaction definitions (including multimers and interaction regions)
    - Validates biological constraints (DeepLoc, homo-oligomer, number of baits)

    Returns:
    -------
    Informations_dict : dict
        Dictionary containing all validated and formatted configuration parameters required by HInt.

    """
    logger.info("Defining informations")
    Informations_dict = dict()
    list_inf = ["Signal_peptide", "Homo-oligomer", "Interact_with", "Custom_interactions", "Organism", "DeepLoc", "Regions", "Multimer_bait", "AlphaFold", "Max_protein_length", "Min_protein_length", "Path_Uniprot_ID", "Path_Database", "Path_Pickle_Feature", "Path_Singularity_Image"]
    with open("HInt.txt", "r") as file :
        for lines in file :
            if ":" in lines :
                info = lines.split("#")[0]
                informations_name = info.split(":")[0].strip().strip("\n")
                informations = info.split(":")[1].strip().strip("\n")
                Informations_dict[informations_name] = informations
    for info in list_inf :
        if info not in Informations_dict.keys() : #if settings file is not authentic
            if info in ["Path_Uniprot_ID", "Path_Database", "Path_Pickle_Feature"] :
                raise ValueError(f"HInt.txt file is compromised, verify the file. {info} is missing")
            elif info in ["Signal_peptide","Homo-oligomer","Regions","Multimer_bait","DeepLoc","AlphaFold","Max_protein_length","Min_protein_length","Organism","Interact_with","Custom_interactions"] :
                Informations_dict[info] = ""

    ### Normalize all configuration values
    for informations_key in Informations_dict.keys() : #verify all informations and set default value
        if type(Informations_dict[informations_key]) is str and Informations_dict[informations_key].endswith("/") : #avoid error in path
            Informations_dict[informations_key] = Informations_dict[informations_key][:-1]
        if len(Informations_dict[informations_key]) == 0 :
            logger.info(f'{informations_key} is empty')
            if informations_key == "Path_ccp4" :
                if os.path.isdir("/opt/xtal/ccp4-9") == True :
                    logger.info("Set ccp4 path by default on /opt/xtal/ccp4-9")
                    Informations_dict[informations_key] = "/opt/xtal/ccp4-9"
                else :
                    raise ValueError("Path_ccp4 is empty and ccp4 is not found in /opt/xtal/ccp4-9. You need to install ccp4 or set the path of ccp4 in HInt.txt")
            elif informations_key == "Path_Database" :
                if os.path.isdir("./alphadata") == True :
                    logger.info("Set AlphaFold data by default on ./alphadata")
                    Informations_dict[informations_key] = "./alphadata"
                else :
                    raise ValueError("Path_Database is empty. You need to download database or set the path of AlphaFold data in HInt.txt")
            elif informations_key == "Path_Pickle_Feature" :
                logger.info("Set pickle feature path by default on ./feature")
                Informations_dict[informations_key] = "./feature"
            elif informations_key == "Signal_peptide" :
                Informations_dict[informations_key] = "None"
            elif informations_key == "Homo-oligomer" :
                Informations_dict[informations_key] = "1"
            elif informations_key == "DeepLoc" :
                Informations_dict[informations_key] = "None"
            elif informations_key == "AlphaFold" :
                Informations_dict[informations_key] = "2"
                logger.info("Set AlphaFold version by default on AlphaFold2")
            elif informations_key == "Min_protein_length" :
                Informations_dict[informations_key] = "20"
                logger.info("Minimum length for prey protein set by default 20 to AA")
            elif informations_key == "Max_protein_length" :
                Informations_dict[informations_key] = ""
            elif informations_key == "Organism" :
                Informations_dict[informations_key] = "None"
            
        if len(Informations_dict[informations_key]) != 0 :
            if informations_key == "Path_Database" :
                if os.path.isdir(Informations_dict[informations_key]) == False :
                    raise ValueError(f"Path set for database doesn't exist : {Informations_dict[informations_key]}")
            if informations_key == "Path_ccp4" :
                if os.path.isdir(Informations_dict[informations_key]) == False :
                    raise ValueError (f"Path set for ccp4 doesn't exist : {Informations_dict[informations_key]}")
            if informations_key == "Custom_interactions" :
                if os.path.isfile(Informations_dict[informations_key]) == False :
                    raise ValueError(f"Custom interactions file doesn't exist : {Informations_dict[informations_key]}")
                Informations_dict["DeepLoc"] = "None"
                Informations_dict["Max_protein_length"] = ""
                Informations_dict["Min_protein_length"] = "0"
                Informations_dict["Signal_peptide"] = "None"
                

        ### Parse protein-protein interaction definitions
        # Multiple baits
        # Multimeric baits
        # Region-specific interactions
        if informations_key == "Interact_with" :
            regions_dict = dict()
            new_baits_list = list()
            if "[" in Informations_dict["Interact_with"] : #create multimer for bait
                list_complex = [prot.strip("[").strip(",").strip() for prot in Informations_dict["Interact_with"].split("]")]
                if "" in list_complex :
                    list_complex.remove("")
                nbr_baits = len(list_complex)
                list_baits = [prot.strip("[").strip("]") for prot in Informations_dict["Interact_with"].split(",")]
                Informations_dict["Multimer_bait"] = list_complex
            else :
                list_baits = [prot.strip(",").strip() for prot in Informations_dict["Interact_with"].split(",")]
                nbr_baits = len(list_baits)
                Informations_dict["Multimer_bait"] = list_baits
            if nbr_baits > 3 :
                raise ValueError("HInt don't support more than 3 differents baits")
            for prot in list_baits :
                if "-" in prot and "(" in prot and ")" in prot : #if region is specified for the bait :
                    name_prot = prot.split("(")[0]
                    new_baits_list.append(name_prot.strip())
                    regions_dict[name_prot.strip()] = prot.split("(")[1].strip(")")
                    if regions_dict[name_prot.strip()].split("-")[0] == "0" or regions_dict[name_prot.strip()].split("-")[1] == "0" :
                        raise ValueError(f"HInt don't support region with 0 for protein bait : {name_prot.strip()}")
                    for i,multimer in enumerate(Informations_dict["Multimer_bait"]) :
                        if prot in multimer :
                            new_multimer = multimer.replace(prot,name_prot.strip())
                            Informations_dict["Multimer_bait"][i] = new_multimer
                else :
                    if prot.strip() in regions_dict.keys() and regions_dict[prot.strip()] != "0-0" :
                        raise ValueError(f"HInt don't support multiple regions for protein bait : {prot.strip()}")
                    regions_dict[prot.strip()] = "0-0"
                    new_baits_list.append(prot.strip())
                
            Informations_dict["Regions"] = regions_dict
            Informations_dict["Interact_with"] = new_baits_list
        
        ### Homo-oligomer check
        if informations_key == "Homo-oligomer" :
            if int(Informations_dict[informations_key]) == False :
                raise ValueError(f"Homo-oligomer is not an integer")
            if Informations_dict[informations_key] == "0" :
                Informations_dict[informations_key] = "1"
        ### Organism check
        if informations_key == "Organism" :
            if Informations_dict[informations_key] not in ["arch", "gram+", "gram-", "euk", "None"] :
                raise ValueError(f"Incorrect Organism value : {Informations_dict[informations_key]}")
        
        ### DeepLoc check
        if informations_key == "DeepLoc" :
            if Informations_dict["Organism"] == "euk" : #euk
                for value in Informations_dict[informations_key].split(",") :
                    if value.strip()  not in ["Cytoplasm", "Nucleus", "Extracellular", "Cell membrane", "Mitochondrion", "Plastid", "Endoplasmic reticulum", "Lysosome/Vacuole", "Golgo apparatus", "Peroxisome", "None"] :
                        raise ValueError(f"Incorrect DeepLoc value : {value}")
            else : #other
                for value in Informations_dict[informations_key].split(","):
                    if value.strip()  not in ["Cell wall & surface", "Extracellular", "Cytoplasmic", "Cytoplasmic Membrane", "Outer Membrane", "Periplasmic", "None"] :
                        raise ValueError(f"Incorrect DeepLocPro value : {value}")
    
    return(Informations_dict)

def run_deeploc(file, org, need_DeepLoc, GPU) :
    """
    Run DeepLoc (DeepLoc2 or DeepLocPro) to predict the subcellular localization of proteins requiring DeepLoc annotation.

    - Extracts protein sequences (with signal peptide handling) from a File_proteins object
    - Writes a temporary FASTA file containing only proteins needing DeepLoc prediction
    - Runs the appropriate DeepLoc software depending on the organism type
    - Parses the output CSV file
    - Stores predicted localizations in the result dictionary

    Parameters :
    ----------
    file : object of class File_proteins
    org : str
    need_DeepLoc : list
    GPU : list

    """
    result_dict = file.get_result_dict()
    prot_seq = file.get_proteins_sequence_SP()
    deeploc = file.get_deeploc()
    GPU_str = ""
    for nbr_GPU in GPU :
        GPU_str += nbr_GPU + ","
    GPU_str = GPU_str.strip(",")
    file_name = file.get_file_name().split("/")[-1]
    ext_f = "." + file_name.split(".")[-1]
    fasta_file = file_name.replace(ext_f,"_msa.fasta")

    if org == "euk" :
        logger.info("Start DeepLoc eucaryote")
        software = "deeploc2"
        cmd = f"CUDA_VISIBLE_DEVICES={GPU_str} {software} -f log_file/{fasta_file} -o log_file/result_deeploc -d cuda"
    else :
        logger.info("Start DeepLocPro")
        software = "deeplocpro"
        if org == "gram-" :
            group = "negative"
        if org == "gram+" :
            group = "positive"
        if org == "arch" :
            group = "archaea"
        cmd = f"CUDA_VISIBLE_DEVICES={GPU_str} {software} -f log_file/{fasta_file} -o log_file/result_deeploc -d cuda -g {group}" #deeplocpro don't use all GPU


    batch_size = 5000 #limits DeepLoc OOM error
    for batch_start in range(0, len(need_DeepLoc), batch_size):
        if os.path.exists("log_file/result_deeploc") == True :
            os.system("rm -r log_file/result_deeploc")
        dp_lines = str()
        batch = need_DeepLoc[batch_start:batch_start + batch_size]
        for protein in batch :
            dp_lines += ">"+protein+"\n"+prot_seq[protein]+"\n"
        with open(f"log_file/{fasta_file}", "w") as dp_file :
            dp_file.write(dp_lines)



        os.system(cmd)
        DeepLoc_file = os.listdir(f"log_file/result_deeploc")
        if software == "deeplocpro" :
            min_index = 3
            min_score = 0.1
            index_name = 1
        else :
            min_index = 4
            min_score = 0.4
            index_name = 0
        with open(f"log_file/result_deeploc/{DeepLoc_file[0]}", "r") as DL_file :
            reader = csv.reader(DL_file, delimiter=',')
            for index, line in enumerate(reader) :
                compartment = str()
                if index == 0 :
                    first_line = line #save title name
                else :
                    protein = line[index_name]
                    for index, score in enumerate(line) :
                        if index >= min_index and float(score) > min_score :
                            compartment += first_line[index] + "|"
                    compartment = compartment.strip("|")
                    
                    deeploc[protein] = compartment
                    result_dict[protein]["DeepLoc"] = deeploc[protein]
        file.set_result_dict(result_dict)
    file.set_deeploc(deeploc)



def run_SP (file, Informations_dict, need_SP, need_msa) :
    """
    Remove signal peptides from protein sequences using SignalP and generate new FASTA sequences without signal peptides.

    - Runs SignalP on proteins requiring signal peptide (SP) detection
    - Extracts cleavage positions from SignalP output
    - Generates new sequences without signal peptides
    - Updates internal sequence storage
    - Returns the list of proteins still requiring MSA computation
    - Updates the result dictionary with signal peptide presence/absence

    If a protein already has an MSA but does not yet have a sequence without signal peptide, it will be processed here but not returned for MSA.

    Parameters :
    ----------
    file : object of class File_proteins
    Informations_dict : dict
    need_SP : list 
        List of protein identifiers requiring signal peptide detection/removal.
    need_msa : list
        List of protein identifiers requiring MSA generation.

    Returns :
    ----------
    need_msa : list
    """
    final_file = str()
    SP_signal = 0
    file_name = file.get_file_name().split("/")[-1]
    ext_f = "." + file_name.split(".")[-1]
    fasta_file = file_name.replace(ext_f,"_msa.fasta")
    output_file = fasta_file.replace(".fasta","")
    new_fasta_dict = file.get_proteins_sequence_no_SP()
    result_dict = file.get_result_dict()
    if_prot_SP = file.get_prot_SP()
    prot_SP_len = dict()

    file.create_fasta_file(True, need_SP)
    cmd = f"signalp -fasta log_file/{fasta_file} -org {Informations_dict['Organism']} -prefix log_file/{output_file}"
    os.system(cmd)

    file_signalp = fasta_file.replace(".fasta","_summary.signalp5")
    with open(f"log_file/{file_signalp}","r") as fh :
        for line in fh :
            new_line = line.split("\t")
            if new_line[1] != "OTHER" and new_line[0][0] != "#" and "-" in line :
                prot_SP_len[new_line[0]] = new_line[len(new_line)-1].split("-")[1].split(".")[0]
                result_dict[new_line[0]]["Signal_peptide"] = "Yes"
                if_prot_SP[new_line[0]] = "Yes"
            elif new_line[0][0] != "#" :
                result_dict[new_line[0]]["Signal_peptide"] = "No"
                if_prot_SP[new_line[0]] = "No"
    with open(f"log_file/{fasta_file}", "r") as fa_file :
        for line2 in fa_file :
            new_line2 = line2
            if SP_signal == 0 and line2[0] != ">" :
                new_line2 = line2
                new_fasta_dict[save_key] = line2.strip("\n")
            if int(SP_signal) > 0 :
                new_line2 = line2[int(SP_signal)-1:len(line2)]
                new_fasta_dict[save_key] = line2[int(SP_signal)-1:len(line2)].strip("\n")
                SP_signal = 0
            if line2[0] == ">" :
                save_key = line2[1:len(line2)-1]
                if str(line2[1:len(line2)-1]) in prot_SP_len.keys() :
                    SP_signal = prot_SP_len[line2[1:len(line2)-1]]
            final_file = final_file + new_line2

    file.set_proteins_sequence_no_SP(new_fasta_dict)
    file.set_result_dict(result_dict)
    file.set_prot_SP(if_prot_SP)
    return need_msa

def check_exist_MSA (file, Informations_dict, need_msa) :
    """
    Check for the existence of precomputed MSAs.
    - Searches for precomputed MSA
    - Updates the list of proteins requiring MSA generation based on existing files

    Parameters :
    ----------
    file : object of class File_proteins
    Informations_dict : dict
    need_msa : list

    Returns :
    ----------
    new_need_msa : list
        List of protein identifiers still requiring MSA generation after checking for existing files.
    """
    new_fasta_dict = file.get_proteins_sequence_no_SP()
    new_need_msa = list()
    for prot in need_msa : 
        if os.path.isfile(f"{Informations_dict['Path_Pickle_Feature']}/{prot}.a3m") == False :
            new_need_msa.append(prot)
        if os.path.isfile(f"{Informations_dict['Path_Pickle_Feature']}/{prot}.a3m") == True : #if MSA already exist but have SP
            with open(f"{Informations_dict['Path_Pickle_Feature']}/{prot}.a3m", "r") as msa_file :
                first_line = ""
                b = "no"
                for line in msa_file :
                    if b == "yes" :
                        first_line = line.strip("\n")
                        break
                    if line[0] == ">" :
                        b = "yes"
            if first_line != new_fasta_dict[prot] : #if sequence with SP is different from sequence without SP, modify the MSA file with the new sequence without SP
                cmd_rm = f"rm -r {Informations_dict['Path_Pickle_Feature']}/{prot}*"
                os.system(cmd_rm)
                new_need_msa.append(prot)
    return new_need_msa

def link_result_dirs (Informations_dict, compounds=False) :
    """
    Write the models in Path_Structures (optional in HInt.txt) instead of the screen directory.

    The result directories (./result_PPI_int, ./result_homo_int, ./result_custom, ./result_Compounds) become
    symbolic links to Path_Structures/result_*, so the rest of HInt keeps using the same paths.
    Only the directories of the interactions of HInt.txt are created.

    Parameters :
    ----------
    Informations_dict : dict
    compounds : bool
        The input file contains compounds (known once the File_proteins object is created).
    """
    Path_Structures = os.path.expanduser(os.path.expandvars(Informations_dict.get("Path_Structures", "")))
    if Path_Structures == "" or os.path.realpath(Path_Structures) == os.path.realpath(".") :
        return
    interaction_types = []
    if Informations_dict["Interact_with"] != [''] :
        interaction_types.append("Compounds" if compounds else "PPI_int")
    if int(Informations_dict["Homo-oligomer"]) > 1 :
        interaction_types.append("homo_int")
    if Informations_dict.get("Custom_interactions", "") != "" :
        interaction_types.append("custom")
    for interaction_type in interaction_types :
        name = f"result_{interaction_type}"
        target = os.path.abspath(os.path.join(Path_Structures, name))
        os.makedirs(target, exist_ok=True)
        if os.path.islink(name) :
            if os.path.realpath(name) == os.path.realpath(target) :
                continue
            os.remove(name) # link to an old Path_Structures
        elif os.path.isdir(name) :
            if os.listdir(name) :
                raise ValueError(f"./{name} already contains models. Move its content to {target} or remove Path_Structures from HInt.txt.")
            os.rmdir(name)
        os.symlink(target, name)
        logger.info(f"Models of {interaction_type} written in {target}")

def set_species_env (Path_Pickle_Feature, Path_Database, cache_name="uniprot_species_cache.sqlite") :
    """
    Set the species databases read by create_individual_features.py to pair MSAs.

    Parameters :
    ----------
    Path_Pickle_Feature : str
    Path_Database : str
    cache_name : str
        File of the UniProt accession -> taxid cache, in Path_Pickle_Feature.
    """
    os.environ.setdefault("ALPHAPULLDOWN_SPECIES_CACHE", os.path.abspath(f"{Path_Pickle_Feature}/{cache_name}")) #Shared UniProt accession -> taxid cache for every create_individual_features.py process
    local_species_db = os.path.join(Path_Database, "uniref30_2302_species.sqlite")
    if os.path.exists(local_species_db) :
        os.environ.setdefault("ALPHAPULLDOWN_LOCAL_SPECIES_DB", os.path.abspath(local_species_db))

def create_feature (file, Informations_dict, GPU, CPU, need_msa, need_pkl, use_afdb=True, local_search_threshold=10, afdb_only=False) :
    """
    Generate MSAs and AlphaFold feature pickle files for a set of proteins.

    - Searches for precomputed MSAs in the AlphaFold database
    - Generates MSAs using ColabFold/MMseqs2 when missing
    - Uses CPU parallelization (mafft) and GPU acceleration (MMseqs2 GPU)
    - Updates the lists of proteins requiring MSA or pickle generation

    Parameters :
    ----------
    file : object of class File_proteins
    informations_dict : dict
    GPU : list
    CPU : int
    need_msa : list
    need_pkl : list
    use_afdb : bool
        Search precomputed MSAs in the AlphaFold database (needs internet access).
    local_search_threshold : int
        Minimum number of proteins to run the local MMseqs2-GPU search (colabfold_search).
    afdb_only : bool
        Only download MSAs from the AlphaFold database.

    """
    Path_Database = Informations_dict["Path_Database"]
    Path_Pickle_Feature = Informations_dict["Path_Pickle_Feature"]
    AF_version = Informations_dict["AlphaFold"]
    uniprot_prot = file.get_uniprot_prot()
    prot_no_SP = file.get_proteins_sequence_no_SP()
    prot_SP = file.get_proteins_sequence_SP()
    file_name = file.get_file_name()
    ext_f = "." + file_name.split(".")[-1]
    msa_name = file_name.replace(ext_f,"_msa.fasta")
    new_need_pkl = list()
    retry_queue = list()
    GPU_str = str()
    for nbr_GPU in GPU :
        GPU_str += nbr_GPU + ","
    GPU_str = GPU_str.strip(",")
    #logger.info(f"GPU use : {GPU_str}")
    logger.info(f"{len(need_msa)} proteins need MSA")
    logger.info(f"{len(need_pkl)} proteins need pkl files")
    if os.path.exists(Path_Pickle_Feature) == False :
        os.system(f"mkdir {Path_Pickle_Feature}")
        
    set_species_env(Path_Pickle_Feature, Path_Database)

    def AFDB_msa_search(Path_Pickle_Feature,prot_SP,prot_no_SP,generated_msa) :
        retry_queue = list() #list of protein to retry if error during MSA search in AFdb (too many request on server)
        with ThreadPoolExecutor(max_workers=max_workers_mafft) as executor :
            for protein in generated_msa : #check if prot have an MSA in alphafold database
                l_p =  len(protein)
                if l_p >= 5 and l_p <= 10 and "_" not in protein and protein in uniprot_prot : #if not, is not an UniprotID #avoid name with UniprotID but different sequence
                    on_afdb = True
                    time.sleep(0.2) #avoid too many request on AFdb server
                    url = f"https://alphafold.ebi.ac.uk/files/msa/AF-{protein}-F1-msa_v6.a3m" #do it linearly because of error with parallelization, due to too many request on AFdb server
                    msa_in = f"{Path_Pickle_Feature}/{protein}.a3m"
                    result = subprocess.run(["wget", "-O", msa_in, url], stderr=subprocess.PIPE)
                    if result.returncode != 0 :
                        err = result.stderr.decode()
                        on_afdb = False
                        if "403" in err : #403 error mean that MSA is not available in AFdb
                            os.remove(msa_in)
                            break
                        if "429" in err or "Too Many Requests" in err :
                            retry_queue.append(protein)
                        else :
                            os.remove(msa_in)
                    else :
                        nbr_line = sum(1 for _ in open(msa_in))
                        if nbr_line < 3 : #if MSA have only 1 sequence, not useful for AF2 prediction, so generated it with mmseqs2
                            on_afdb = False
                            os.remove(msa_in)
                    if on_afdb == True :
                        SP = len(prot_SP[protein]) - len(prot_no_SP[protein])
                        if SP > 0 : #if no SP don't modify the MSA
                            executor.submit(fetch_trim_mafft, protein, Path_Pickle_Feature, prot_SP, prot_no_SP)
                        logger.info(f"MSA for {protein} processed")
                        need_msa.remove(protein) #msa found
                        new_need_pkl.append(protein)
        return retry_queue

    start = time.time()
    generated_msa = copy.deepcopy(need_msa)
    if need_msa != [] and use_afdb :
        #ThreadPool to parallelise Mafft
        max_workers_mafft = CPU # how many jobs in parallel

        #Look for MSA in AlphaFold database
        logger.info(f"Searching for MSAs in the AlphaFold database")

        retry_queue = AFDB_msa_search(Path_Pickle_Feature,prot_SP,prot_no_SP,generated_msa)

        while retry_queue != [] : #retry if error during MSA search in AFdb
            retry_queue = AFDB_msa_search(Path_Pickle_Feature,prot_SP,prot_no_SP,retry_queue)

        logger.info("MSA search in the AlphaFold database completed")

    if afdb_only :
        return new_need_pkl
    file.create_fasta_file(False, need_msa, need_pkl)

    if len(need_msa) >= local_search_threshold and len(need_msa) > 0 : #Just for the first batch
        if len(GPU_str.split(",")) >= 4 : #Due to error by using mmseqGPU with more than 3 GPU 
            GPU_str = GPU_str[:-2]
        cmd = f"CUDA_VISIBLE_DEVICES={GPU_str} colabfold_search ./log_file/{msa_name} {Path_Database} {Path_Pickle_Feature} --db-load-mode 2 --gpu 1 2>&1 | tee -a ./log_file/HInt.log"  
        os.system(cmd)
        new_need_pkl.extend(need_msa)
        need_msa = list()
        
    #Create MSA files with ColabFold MMseqs2 classic pipeline for proteins without MSA, and pickle files for proteins generated with MMseqs2 GPU
    re_search_templates_mmseqs2 = "False"

    if len(need_msa) > 0 :
        max_workers_feature = CPU
        futures_list = []
        with ThreadPoolExecutor(max_workers=max_workers_feature) as executor : #CPU parallelization
            for protein in need_msa :
                msa_name = f"{Path_Pickle_Feature}/{protein}_msa.fasta"
                cmd = feature_cmd(msa_name, Path_Database, Path_Pickle_Feature, re_search_templates_mmseqs2)
                futures_list.append(executor.submit(create_ind_feature, protein, msa_name, prot_no_SP, cmd))
    end = time.time()
    elapsed = end - start

    if len(generated_msa) > 0 :
        logger.info("MSA creation took "+ str(elapsed/60)+" minutes")

    #Create pkl files for proteins without pkl file (from MSA found in AFdb or error during MSA generation with ColabFold mmseqs2)
    if len(need_pkl) > 0 :
        max_workers_feature = CPU
        futures_list = []

        with ThreadPoolExecutor(max_workers=max_workers_feature) as executor : #CPU parallelization
            for protein in need_pkl :
                pkl_file = f"{Path_Pickle_Feature}/{protein}_pkl.fasta"
                cmd2 = feature_cmd(pkl_file, Path_Database, Path_Pickle_Feature, re_search_templates_mmseqs2)
                futures_list.append(executor.submit(create_ind_feature, protein, pkl_file, prot_no_SP, cmd2))
    return new_need_pkl

def feature_cmd (fasta_path, Path_Database, Path_Pickle_Feature, re_search_templates_mmseqs2=None) :
    """
    Build the create_individual_features.py command for one FASTA file.

    Parameters :
    ----------
    fasta_path : str
    Path_Database : str
    Path_Pickle_Feature : str
    re_search_templates_mmseqs2 : str or None

    Returns :
    ----------
    cmd : list
    """
    cmd = ["create_individual_features.py",
    f"--fasta_paths={fasta_path}",
    f"--data_dir={Path_Database}",
    "--save_msa_files=True",
    f"--output_dir={Path_Pickle_Feature}",
    "--max_template_date=2024-05-02",
    "--skip_existing=True",
    "--use_mmseqs2=True",
    "--use_precomputed_msas=True"]
    if re_search_templates_mmseqs2 is not None :
        cmd.append(f"--re_search_templates_mmseqs2={re_search_templates_mmseqs2}")
    return cmd

def create_ind_feature (protein, pkl_file, prot_no_SP, cmd, log_path="./log_file/HInt.log") :
    """
    Create a pickle file for a single protein using the create_individual_features.py script. Allow parallelization.
    
    Parameters :
    ----------
    protein : str
    pkl_file : str
    prot_no_SP : dict
    cmd : str
    log_path : str
    """
    with open(pkl_file, "w") as pkl_f :
        pkl_f.write(f">{protein}\n{prot_no_SP[protein]}\n")
    with open(log_path, "a") as log_f :
        process = subprocess.Popen(cmd, stderr=subprocess.STDOUT,stdout=subprocess.PIPE, text=True, bufsize=1, universal_newlines=True)
        for line in process.stdout :
            print(line, end="", flush=True)  # stream live
            log_f.write(f"[{protein}] {line}")
            log_f.flush()  
        os.remove(pkl_file)
        process.wait()

def fetch_trim_mafft (protein, Path_Pickle_Feature, prot_SP, prot_no_SP) :
    """
    Trim signal peptides if present, and realign the MSA using MAFFT.

    - Removes signal peptide residues from all sequences when necessary
    - Filters out excessively short or invalid sequences after trimming
    - Realigns the trimmed MSA using MAFFT
    - Reformats the alignment back to A3M format

    Parameters :
    ----------
    protein : str
    Path_Pickle_Feature : str
    prot_SP : dict
    prot_no_SP : dict
    """
    msa_in = f"{Path_Pickle_Feature}/{protein}.a3m"
    aln_out = f"{Path_Pickle_Feature}/{protein}.aln"
    
    SP = len(prot_SP[protein]) - len(prot_no_SP[protein])
    trimmed_records = []
    for rec in SeqIO.parse(msa_in, "fasta") :
        new_seq = rec.seq[SP:]
        len_aa_count = sum(1 for c in new_seq if c.isupper())
        if len_aa_count < 10 or not any(c.isupper() for c in str(new_seq)) : #skip short sequence after SP cut or sequence don't have aa
            continue
        new_rec = rec[:]
        new_rec.seq = new_seq
        trimmed_records.append(new_rec)

    if trimmed_records :
        with open(msa_in, "w") as msa_file :
            for rec in trimmed_records:
                msa_file.write(f">{rec.description}\n{rec.seq}\n")

    #realign with mafft
    cmd_mafft = f"mafft --quiet --anysymbol --thread 1 --parttree --retree 1 --maxiterate 0 {msa_in} > {aln_out}" #monothread
    subprocess.run(cmd_mafft, shell=True, check=True)

    #reformat a3m
    cmd_reformat = f"reformat.pl fas a3m {aln_out} {msa_in}"
    subprocess.run(cmd_reformat, shell=True, check=True)
    cmd_rm_f = f"rm {aln_out}"
    subprocess.run(cmd_rm_f, shell=True, check=True)

    #delete \n
    all_lines = ""
    with open(msa_in, "r") as in_a3m:
        seq, header = "", None
        for line in in_a3m:
            if line.startswith(">"):
                if header:
                    all_lines += f"{header}\n{seq}\n"
                header = line.strip()
                seq = ""
            else:
                seq += line.strip()
        if header:
            all_lines += f"{header}\n{seq}\n"
    with open(msa_in, "w") as out_a3m:
        out_a3m.write(all_lines)



def filter_signalP (file, Informations_dict, need_msa, need_pkl) :
    """
    Filter proteins based on the presence of a signal peptide using SignalP results.

    - Checks the first amino acid of each protein sequence to determine if a signal peptide is present (assumes sequences without SP start with 'M')
    - Updates the result dictionary with "Signal_peptide" status
    - Filters proteins from MSA and feature generation lists based on the user-specified SignalP
    - Keeps all proteins if no filtering criterion is specified

    Parameters :
    ----------
    file : object of class File_proteins
    Informations_dict : dict
    need_msa : list
    need_pkl : list

    Returns :
    ----------
    need_msa : list
    need_pkl : list
    """
    result_dict = file.get_result_dict()
    possible_prey = file.get_possible_prey()
    new_possible_prey = list()
    SignalP = Informations_dict["Signal_peptide"]
    for protein in possible_prey :
        if SignalP == "None" :
            new_possible_prey.append(protein)
        elif SignalP == result_dict[protein]["Signal_peptide"] :
            new_possible_prey.append(protein)
        elif SignalP != result_dict[protein]["Signal_peptide"] :
            result_dict[protein]["Reason_for_filtering"] = "Signal peptide : SignalP"
            if protein in need_msa :
                need_msa.remove(protein)
            if protein in need_pkl :
                need_pkl.remove(protein)
    if SignalP != "None" :
        logger.info("Protein preys remaining after SignalP filtering : " + str(len(new_possible_prey)))
    file.set_possible_prey(new_possible_prey)
    file.set_result_dict(result_dict)
    return need_msa, need_pkl

def Make_all_MSA_coverage (file, Path_Pickle_Feature, baits, prey) :
    """
    Generate MSA coverage plots for all proteins and create a shallow_MSA summary file.

    - Computes sequence coverage and identity from the MSA
    - Generates a coverage heatmap saved as PDF
    - Determines if the MSA is "shallow" or missing (based on number of sequences)
    - Updates the result dictionary and possible prey list accordingly
    - Writes a summary of shallow MSAs to "log_file/shallow_MSA.txt"

    Parameters :
    ----------
    file : object of class File_proteins
    Path_Pickle_Feature : string
    baits : list
    prey : list
    """
    shallow_MSA = str()
    result_dict = file.get_result_dict()
    prots = copy.copy(prey)
    if baits != [''] :
        prots.extend(baits)
    prot_path = Path(Path_Pickle_Feature)
    for prot in prots :
        pkl_path = prot_path / f"{prot}.pkl"
        pdf_path = prot_path / f"{prot}_coverage.pdf"
        a3m_path = prot_path / f"{prot}.a3m"
        
        if pkl_path.exists() == True :
            if pdf_path.exists() == False :
                #Make coverage plot
                pre_feature_dict = pickle.load(open(f"{Path_Pickle_Feature}/{prot}.pkl","rb"))
                feature_dict = pre_feature_dict.feature_dict
                msa = feature_dict['msa']
                seqid = (np.array(msa[0] == msa).mean(-1))
                seqid_sort = seqid.argsort()
                non_gaps = (msa != 21).astype(float)
                non_gaps[non_gaps == 0] = np.nan
                final = non_gaps[seqid_sort] * seqid[seqid_sort, None]
                plt.figure(figsize=(14, 4), dpi=100)
                plt.subplot(1, 2, 1)
                plt.title(f"Sequence coverage ({prot})")
                plt.imshow(final, interpolation="nearest", aspect="auto", cmap="rainbow_r", vmin=0, vmax=1, origin="lower")
                plt.plot((msa != 21).sum(0), color="black")
                plt.xlim(-0.5, msa.shape[1] - 0.5)
                plt.ylim(-0.5, msa.shape[0] - 0.5)
                plt.colorbar(label="Sequence identity to query", )
                plt.xlabel("Positions")
                plt.ylabel("Sequences")
                plt.savefig(f"{Path_Pickle_Feature}/{prot+('_' if prot else '')}coverage.pdf")
                plt.close()
            #Evaluate MSA depth
            with open(a3m_path) as msa_f :
                real_nb_msa = sum(line.startswith(">") for line in msa_f)
            if real_nb_msa <= 100 and prot not in baits :
                if real_nb_msa < 2 :
                    shallow_MSA += prot + " : " + str(int(real_nb_msa)) + " sequences\n"
                    result_dict[prot]["shallow_MSA"] = "No MSA"
                    result_dict[prot]["Reason_for_filtering"] = "No MSA"
                else :
                    shallow_MSA += prot + " : " + str(int(real_nb_msa)) + " sequences\n"
                    result_dict[prot]["shallow_MSA"] = "Shallow MSA"

            if real_nb_msa <= 100 and prot in baits :
                logger.warning(f"This bait : {prot} have a shallow MSA with {int(real_nb_msa)} sequences. Predicted interactions involving this protein should be interpreted with caution.")
        else :
            result_dict[prot]["shallow_MSA"] = "No MSA"
            shallow_MSA += prot + " : 0  sequences\n"
    with open("log_file/shallow_MSA.txt", "a") as MSA_file :
        MSA_file.write(shallow_MSA)
    file.set_result_dict(result_dict)


def filter_length (file, Informations_dict, need_msa, need_pkl, need_DeepLoc) :
    """
    Filter proteins based on their sequence length and update the list of possible preys.

    - Uses the full sequence (including signal peptide) to evaluate protein length
    - Filters proteins that are either too short or too long according to user-defined thresholds
    - Updates the result dictionary with a reason for filtering
    - Removes filtered proteins from MSA, pickle, and DeepLoc processing lists
    - Updates the File_proteins object with the new prey list

    Parameters :
    ----------
    file : object of class File_proteins
    Informations_dict : dict
    need_msa : list
    need_pkl : list
    need_DeepLoc : list

    Returns :
    ----------
    need_msa : list
    need_pkl : list
    need_DeepLoc : list
    """
    result_dict = file.get_result_dict()
    sequence_dict = file.get_proteins_sequence_SP() #use sequence with SP for length filtering
    possible_prey = file.get_possible_prey()
    if Informations_dict["Max_protein_length"] == "" : #not set by default, depend of GPU memory
        max_length = 100000
    else :
        max_length = int(Informations_dict["Max_protein_length"])
    min_length = int(Informations_dict["Min_protein_length"]) #set by default to 20
    new_possible_prey = list()
    for protein in possible_prey :
        if len(sequence_dict[protein]) < max_length and len(sequence_dict[protein]) > min_length :
            new_possible_prey.append(protein)
        else :
            result_dict[protein]["Reason_for_filtering"] = "length filtering"
            if protein in need_msa :
                need_msa.remove(protein)
            if protein in need_pkl :
                need_pkl.remove(protein)
            if protein in need_DeepLoc :
                need_DeepLoc.remove(protein)
    logger.info("Protein preys remaining after length filtering : " + str(len(new_possible_prey)))
    file.set_possible_prey(new_possible_prey)
    file.set_result_dict(result_dict)
    return(need_msa, need_pkl, need_DeepLoc)


def filter_deeploc (file, Informations_dict, need_msa, need_pkl) :
    """
    Filter proteins based on predicted cellular localization and update the prey list as well as the MSA and pickle processing lists.

    - Compares each protein's predicted DeepLoc localization(s) with the user-specified allowed localizations
    - Keeps proteins matching at least one allowed localization
    - Marks proteins that do not match as filtered in the result dictionary
    - Updates the need_msa and need_pkl lists to include only proteins that pass the filter or are baits

    Parameters :
    ----------
    file : object of class File_proteins
    Informations_dict : dict
    need_msa : list
    need_pkl : list

    Returns :
    ----------
    new_need_msa : list
    new_need_pkl : list
    """
    localisation = Informations_dict["DeepLoc"].split(",")
    localisation = [loc.strip() for loc in localisation]
    deeploc = file.get_deeploc()
    possible_baits = Informations_dict["Interact_with"]
    possible_prey = file.get_possible_prey()
    result_dict = file.get_result_dict()
    new_possible_prey = list()
    new_need_msa = list()
    new_need_pkl = list()
    for protein in possible_prey :
        for loc in deeploc[protein].split("|") :
            if loc in localisation :
                new_possible_prey.append(protein)
                break #stop the loop if one localisation is correct
        if protein not in new_possible_prey :
            result_dict[protein]["Reason_for_filtering"] = "Cellular localisation : DeepLoc"
    for prot_msa in need_msa :
        if prot_msa in new_possible_prey or prot_msa in possible_baits :
            new_need_msa.append(prot_msa)
    for prot_pkl in need_pkl :
        if prot_pkl in new_possible_prey or prot_pkl in possible_baits :
            new_need_pkl.append(prot_pkl)
    logger.info("Protein prey remaining after DeepLoc filtering : " + str(len(new_possible_prey)))
    file.set_possible_prey(new_possible_prey)
    file.set_result_dict(result_dict)
    return(new_need_msa, new_need_pkl)


def Generate_scripts (file, Informations_dict, Interaction_file, bait, vram=None) :
    """
    Prepare the list of interaction jobs, taking into account protein lengths and GPU VRAM constraints to avoid out-of-memory (OOM) errors.

    - Estimates the maximum number of amino acids allowed based on available GPU VRAM
    - Builds interaction jobs (PPI or homo-oligomeric) only if they fit in memory
    - Skips interactions already computed
    - Records interactions that are too large for the GPU in a log file

    Parameters :
    ----------
    file : object of class File_proteins
    Informations_dict : dict
    Interaction_file : str
    bait : str
    vram : float or None
        VRAM (GiB) of the GPUs used for modeling. If None, read from the first local GPU.

    Returns :
    ----------
    job_with_vram_length : list of tuple
    """
    job_with_vram_length = [] # [(job_str, int_length)]
    OOM_int = ""
    result_dict = file.get_result_dict()
    AF_version = Informations_dict["AlphaFold"]
    possible_prey = file.get_possible_prey()
    length_prot = file.get_length_prot()
    regions = Informations_dict["Regions"]

    # Estimate max amino acids based on GPU VRAM (choose first GPU as reference)
    if vram is None :
        pynvml.nvmlInit()
        handle = pynvml.nvmlDeviceGetHandleByIndex(0)
        mem_info = pynvml.nvmlDeviceGetMemoryInfo(handle)
        vram = (mem_info.total / 1024**2) * 0.001  # GiB
        pynvml.nvmlShutdown()
    max_aa = int((0.0000627 + math.sqrt(0.0000627**2 - 4*0.00000332*(3.8 - vram))) / (2*0.00000332))
    
    if (Interaction_file == "PPI_int" or Interaction_file == "Compounds") and bait != "" :
        # Determine bait length and region
        complexe = "," in bait
        if complexe :

            save_multimer = bait
            bait_file = save_multimer.replace(",", "_and_")
            counts = Counter(bait_file.split("_and_"))
            bait_file = "_and_".join(f"{u}_homo_{n}er" if n > 1 else u for u, n in counts.items())
            bait_for_job = save_multimer.replace(",", ";")
            length = sum(length_prot[prot] for prot in save_multimer.split(","))
            for prot in save_multimer.split(",") :
                if regions[prot] != "0-0":
                    start, end = int(regions[prot].split("-")[0]), int(regions[prot].split("-")[1])
                    bait_file = bait_file.replace(prot, f"{prot}_{start}-{end}")
                    bait_for_job = bait_for_job.replace(prot, f"{prot},{start}-{end}")
        else :
            length = length_prot[bait]
            if regions[bait] != "0-0" :
                start, end = int(regions[bait].split("-")[0]), int(regions[bait].split("-")[1])
                bait_file = f"{bait}_{start}-{end}"
                bait_for_job = f"{bait},{start}-{end}"
            else : 
                bait_file = bait
                bait_for_job = bait

        # Build job list
    if Interaction_file == "PPI_int" and bait != "" :
        copy_possible_prey = copy.deepcopy(possible_prey)  # To avoid modifying the list while iterating
        for prey in copy_possible_prey :
            int_length = length + length_prot[prey]

            # Check if model already exists
            if AF_version == "3" :
                path1 = glob.glob(f"./result_{Interaction_file}/{bait_file}_and_{prey}/*_model.cif")
                path2 = glob.glob(f"./result_{Interaction_file}/{prey}_and_{bait_file}/*_model.cif")
            else : # AF_version == "2"
                path1 = glob.glob(f"./result_{Interaction_file}/{bait_file}_and_{prey}/ranked_0.pdb")
                path2 = glob.glob(f"./result_{Interaction_file}/{prey}_and_{bait_file}/ranked_0.pdb")

            if len(path1) == 0 and len(path2) == 0 :
                if int_length <= max_aa :
                    job_str = f"{bait_for_job};{prey}\n"
                    vram_length = 3.8 + (-0.0000627) * int_length + 0.00000332 * int_length**2
                    job_with_vram_length.append((job_str, vram_length))
                else :
                    OOM_int += f"{bait_for_job};{prey}\n"
                    result_dict[prey][f"Reason_for_filtering"] = "Interaction too large for your GPU, possible prey"
                    possible_prey.remove(prey)
    
    if Interaction_file == "PPI_int" and bait == "" : # To generate only prey structures
        copy_possible_prey = copy.deepcopy(possible_prey)  # To avoid modifying the list while iterating
        for prey in copy_possible_prey :
            int_length = length_prot[prey]

            # Check if model already exists
            if AF_version == "3" :
                path = glob.glob(f"./result_{Interaction_file}/{prey}/*_model.cif")
            else : # AF_version == "2"
                path = glob.glob(f"./result_{Interaction_file}/{prey}/ranked_0.pdb")

            if len(path) == 0 :
                if int_length <= max_aa :
                    job_str = f"{prey}\n"
                    vram_length = 3.8 + (-0.0000627) * int_length + 0.00000332 * int_length**2
                    job_with_vram_length.append((job_str, vram_length))
                else :
                    OOM_int += f"{prey}\n"
                    result_dict[prey][f"Reason_for_filtering"] = "Interaction too large for your GPU, possible prey"
                    possible_prey.remove(prey)

    if Interaction_file == "custom" :
        with open(Informations_dict["Custom_interactions"], "r") as custom_file :
            for line in custom_file :
                int_length = 0
                line = line.strip("\n")
                if line :
                    for prot in line.split(";") :
                        if prot :
                            if "(" in prot :
                                prot = prot.split("(")[0]
                            if ":" in prot :
                                brut_prot = prot
                                prot = prot.split(":")[0]
                                int_length += length_prot[prot] * (int(brut_prot.split(":")[1])-1)
                            int_length += length_prot[prot]
                    job_str = line.replace("(", ",").replace(")", "")
                    int_file = job_str.replace(";", "_and_").replace(",", "_").replace(":", "_homo_").strip("\n")
                    if "_homo_" in int_file :
                        nbr = int_file.split("_homo_")[1].split("_")[0]
                        int_file = int_file.replace(f"_{nbr}",f"_{nbr}er")
                    if AF_version == "3" :
                        path = glob.glob(f"./result_{Interaction_file}/{int_file}/*_model.cif")
                    else : # AF_version == "2"
                        path = glob.glob(f"./result_{Interaction_file}/{int_file}/ranked_0.pdb")
                    if len(path) == 0 :
                        if int_length <= max_aa :
                            vram_length = 3.8 + (-0.0000627) * int_length + 0.00000332 * int_length**2
                            job_with_vram_length.append((job_str, vram_length))
                        else :
                            OOM_int += f"{job_str}\n"
                            result_dict[int_file][f"Reason_for_filtering"] = "Interaction too large for your GPU, possible prey"

    if Interaction_file == "Compounds" :
        Compounds = file.get_compounds()
        vram_length = 1.9 + (-0.0000627) * length + 0.00000332 * length**2 
        for compound in Compounds.keys() :
            job_str = f"{bait_for_job};{compound}\n"
            path = glob.glob(f"./result_Compounds/{bait_file}_and_{compound}/*_model.cif")
            if len(path) == 0 :
                if os.path.isdir(f"./result_Compounds/{bait_file}_and_{compound}") : #if dir exist and model not exist, rm dir
                    os.system(f"rm -r ./result_Compounds/{bait_file}_and_{compound}")
                job_with_vram_length.append((f"{job_str}", vram_length)) #consider no vram for compound, only for protein bait
            
    if Interaction_file == "homo_int" :
        nbr_oligo = Informations_dict.get("Homo-oligomer", 2)
        for prey in possible_prey :
            int_length = length_prot[prey] * int(nbr_oligo)
            if AF_version == "3" :
                path = glob.glob(f"./result_homo_int/{prey}_homo_{nbr_oligo}er/*_model.cif")
            else :
                path = glob.glob(f"./result_homo_int/{prey}_homo_{nbr_oligo}er/ranked_0.pdb")
            if len(path) == 0 :
                if int_length <= max_aa :
                    job_str = f"{prey}:{nbr_oligo}\n"
                    vram_length = 3.8 + (-0.0000627) * int_length + 0.00000332 * int_length**2
                    job_with_vram_length.append((job_str, vram_length))
                else :
                    OOM_int += f"{prey}:{nbr_oligo}\n"
                    result_dict[prey]["Reason_for_filtering"] = "Homo-oligomer too large for your GPU"
                    possible_prey.remove(prey)


    # Classify job_list in function of int length
    job_with_vram_length.sort(key=lambda x: x[1], reverse=True)


    # Save OOM interactions
    with open("log_file/OOM_interactions.txt", "w") as OOM_file :
        OOM_file.write(OOM_int)

    file.set_possible_prey(possible_prey)
    file.set_result_dict(result_dict)

    return job_with_vram_length


def Generate_first_batch (job_with_vram_length, GPU, multi_job_per_gpu, custom=False) :
    """
    Select the first set of proteins for MSA and PPI generatione

    Parameters :
    ----------
    job_with_vram_length : list of tuple
    GPU : list
    multi_job_per_gpu : str
    custom : Boolean

    Returns :
    ----------
    gpu_jobs : list
    gpu_vram_used : set
    """
    if not job_with_vram_length :
        return

    pynvml.nvmlInit()
    handle = pynvml.nvmlDeviceGetHandleByIndex(int(GPU[0]))
    mem_info = pynvml.nvmlDeviceGetMemoryInfo(handle)
    vram = (mem_info.total / 1024**2) * 0.001  # GiB 
    pynvml.nvmlShutdown()
    gpu_vram_used = {gpu: 0.0 for gpu in GPU}
    gpu_jobs = []

    multi_job_per_gpu = False if multi_job_per_gpu == "False" else True
    if custom :
        prot_vram = {}
        for interaction, job_vram in job_with_vram_length :
            for prot in interaction.strip().split(";") :
                prot = prot.split(":")[0]
                prot_vram[prot] = max(job_vram, prot_vram.get(prot, 0))
        pending = list(prot_vram.items())
    else :
        pending = list(job_with_vram_length)

    for interaction, job_vram in pending :

        sorted_gpus = sorted(GPU, key=lambda g: gpu_vram_used[g])

        launched = False

        for gpu_id in sorted_gpus :

            free = vram - gpu_vram_used[gpu_id]

            if job_vram <= free and (multi_job_per_gpu or len(gpu_jobs) == 0) :
                if custom :
                    gpu_jobs.append(interaction.strip("\n"))
                else :
                    gpu_jobs.append(interaction.split(";")[-1].split(":")[0].strip("\n"))
                gpu_vram_used[gpu_id] += job_vram

                launched = True
                break

        if not launched :
            continue

    return gpu_jobs, gpu_vram_used

def prioritize_by_vram_fit (jobs, first_batch, GPU, interaction_type, max_per_batch=3) :
    """
    Predict algorithm repartition to prioritize MSA generation for the next PPI.

    Parameters :
    ----------
    jobs : list of tuple
    GPU : list
    max_per_batch : int
    interaction_type : str

    Returns :
    ----------
    all_batches : list of list
    """
    pynvml.nvmlInit()
    handle = pynvml.nvmlDeviceGetHandleByIndex(int(GPU[0]))
    max_vram = (pynvml.nvmlDeviceGetMemoryInfo(handle).total / 1024**2) * 0.001  # GiB 
    pynvml.nvmlShutdown()
    if interaction_type != "custom" :
        jobs = [(job.strip().split(";")[-1].split(":")[0], vram) for job, vram in jobs]
        jobs_dict = dict(jobs)
    else :
        jobs_dict = {}
        for job, vram in jobs :
            for prot in job.strip().split(";") :
                prot = prot.split(":")[0]
                jobs_dict[prot] = max(vram, jobs_dict.get(prot, 0))
        jobs = list(jobs_dict.items())

    current_batch = [(job, jobs_dict[job]) for job in first_batch[0] if job in jobs_dict]

    current_jobs = [job for job, _ in current_batch]

    remaining = [(job, vram) for job, vram in jobs if job not in current_jobs]

    all_batches = []
    pending = []
    alternate = 1
 
    while remaining :
        current_batch.sort(key=lambda x: x[1]) #small finish first

        finished_job, finished_vram = current_batch.pop(0)

        total_vram = sum(vram for _, vram in current_batch)
        batch = []

        remaining.sort(key=lambda x: x[1], reverse=True)
        while len(batch) < max_per_batch :
            added = False
            for job, vram in remaining :
                if total_vram + vram <= max_vram or (vram <= finished_vram and alternate % 2 == 0) :
                    alternate += 1
                    batch.append(job)
                    total_vram += vram
                    added = True
                    break
                    
            if not added :
                break

        if not batch :
            continue

        remaining = [
            (job, vram)
            for job, vram in remaining
            if job not in batch
        ]

        for job in batch :
            current_batch.append((job, jobs_dict[job]))

        for job in batch :
            if job not in pending :
                pending.append(job)

        while len(pending) >= max_per_batch :
            all_batches.append(pending[:max_per_batch])
            pending = pending[max_per_batch:]

    if pending :
        all_batches.append(pending)

    return all_batches

def Generate_3D_model (HInt_object, CPU, multi_scoring, send_to_database, Informations_dict, interaction_type, job_with_vram_length, GPU, multi_job_per_gpu, seq_bait={}, compounds_dict={}) :
    """
    Generate 3D models using multiple GPUs and multiprocessing.

    Parameters :
    ----------
    HInt_object :  HInt object
    CPU : int
    multi_scoring : str
    send_to_database : str
    Informations_dict : dict
    interaction_files : str
    job_with_vram_length : list of tuple
    GPU : list
    multi_job_per_gpu : str
    seq_bait : dict
    compounds_dict : dict
    """
    if not job_with_vram_length :
        return

    pynvml.nvmlInit()
    handle = pynvml.nvmlDeviceGetHandleByIndex(int(GPU[0]))
    mem_info = pynvml.nvmlDeviceGetMemoryInfo(handle)
    max_vram = (mem_info.total / 1024**2) * 0.001  # GiB 
    pynvml.nvmlShutdown()

    stop_flag = multiprocessing.Event()
    monitor = multiprocessing.Process(
        target=monitor_vram,
        args=(GPU, stop_flag)
    )
    monitor.start()

    with open("log_file/All_PPI_jobs.txt", "w") as f : #write complete script for informations
        for job, _ in job_with_vram_length :
            if "\n" not in job :
                f.write(job+"\n")
            else :
                f.write(job)
            
    manager(jobs_pending=list(job_with_vram_length),
            HInt_object=HInt_object,
            CPU=CPU,
            multi_scoring=multi_scoring,
            send_to_database=send_to_database,
            Informations_dict=Informations_dict,
            GPU=GPU,
            max_vram=max_vram,
            interaction_type=interaction_type,
            multi_job_per_gpu=multi_job_per_gpu,
            seq_bait=seq_bait,
            compounds_dict=compounds_dict
        )

    stop_flag.set()
    monitor.join()

def manager (jobs_pending, HInt_object, CPU, multi_scoring, send_to_database, Informations_dict, GPU, max_vram, interaction_type, multi_job_per_gpu, seq_bait, compounds_dict) :
    """
    Manage repartition of jobs on GPUs, monitor VRAM usage, and handle job completion.

    Parameters :
    ----------
    jobs_pending : list
    HInt_object : HInt object
    CPU : int
    multi_scoring : str
    send_to_database : str
    Informations_dict : dict
    GPU : list
    max_vram : float
    interaction_type : str
    multi_job_per_gpu : str
    seq_bait : dict
    compounds_dict : dict
    """
    AF_version = Informations_dict["AlphaFold"]
    Path_Database = Informations_dict["Path_Database"]
    Path_Pickle_Feature = Informations_dict["Path_Pickle_Feature"]
    Baits = Informations_dict["Interact_with"]

    cc = subprocess.check_output(["nvidia-smi", "--query-gpu=compute_cap", "--format=csv,noheader", "-i", str(GPU[0])],text=True,).strip().replace(".", "")
    if os.path.exists(f"/scratch") :
        jax_cache_dir = f"/scratch/jax_cache/sm_{cc}"
    else :
        jax_cache_dir = f"{os.path.dirname(Path_Database)}/jax_cache/sm_{cc}"
    compound = None
    manager_proc = multiprocessing.Manager()
    result_queue = manager_proc.Queue()
    multi_job_per_gpu = False if multi_job_per_gpu == "False" else True
    gpu_vram_used = {gpu: 0.0 for gpu in GPU}
    jobs_running = {gpu: [] for gpu in GPU}  # {gpu_id: {job_str: process}}

    scoring_pool = ThreadPoolExecutor(max_workers=1) #scoring in background, one at a time
    scoring_futures = []

    while jobs_pending or any(jobs_running.values()) :

        while not result_queue.empty() :
            status, job, gpu_id, vram = result_queue.get()[:4]
            gpu_vram_used[gpu_id] -= vram
            for i, (j, p, v) in enumerate(jobs_running[gpu_id]) :
                if j == job :
                    p.join()
                    p.close()
                    jobs_running[gpu_id].pop(i)

                    scoring_futures.append(scoring_pool.submit(Score_interaction, HInt_object, Informations_dict, CPU, interaction_type, send_to_database, job, multi_scoring, ""))

                    break

        launched = False
        jobs_rdy = []
        for interaction, job_vram in list(jobs_pending) :
            prots = [p.split(":")[0].split(",")[0] for p in interaction.strip().split(";") if p.strip()]
            if all(os.path.exists(f"{Path_Pickle_Feature}/{prot}.pkl") for prot in prots) :
                jobs_rdy.append((interaction, job_vram))

        for gpu_id in GPU :
            for job, p, vram in list(jobs_running[gpu_id]) :
    
                if p.exitcode is not None and p.exitcode != 0 :
                    p.join()
                    p.close()
                    jobs_running[gpu_id].remove((job, p, vram))
        
                    gpu_vram_used[gpu_id] = max(0.0, gpu_vram_used[gpu_id] - vram)
                        
        for interaction, job_vram in list(jobs_rdy) :
            sorted_gpus = sorted(GPU, key=lambda g: gpu_vram_used[g]) #make PPI on GPU with minimum vram use
            if interaction_type == "Compounds" :
                compound = compounds_dict[interaction.strip("\n").split(";")[-1]] #to just select one compound for each interaction
            for gpu_id in sorted_gpus :

                free = max_vram - gpu_vram_used[gpu_id]
                if job_vram <= free and (multi_job_per_gpu or len(jobs_running[gpu_id]) == 0) :
                    logger.info(f"[GPU {gpu_id}] VRAM available for scheduling: "
                          f"{free:.2f} GB"
                    )

                    p = multiprocessing.Process(target=gpu_job_runner,
                        args=(gpu_id,
                            interaction,
                            job_vram,
                            result_queue,
                            Path_Database,
                            Path_Pickle_Feature,
                            interaction_type,
                            AF_version,
                            seq_bait, 
                            Baits,
                            compound,
                            jax_cache_dir
                        ),
                    )
    
                    p.start()
    
                    gpu_vram_used[gpu_id] += job_vram
                    jobs_running[gpu_id].append((interaction, p, job_vram))
                    jobs_pending.remove((interaction, job_vram))
                    logger.info(
                       f"[GPU {gpu_id}] Job started: '{interaction.strip()}' | "
                       f"PID: {p.pid} | "
                       f"Predicted VRAM: {job_vram:.2f} GB | "
                       f"Predicted total VRAM usage: {gpu_vram_used[gpu_id]:.2f} GB | "
                       f"Active jobs: {len(jobs_running[gpu_id])}"
                    )
                    launched = True
                    break

            if launched :
                break
        if not launched :
            time.sleep(1)
    scoring_pool.shutdown(wait=True)   # wait last scoring
    manager_proc.shutdown()

def gpu_job_runner (gpu_id, interaction_file, vram, result_queue, Path_Database, Path_Pickle_Feature, interaction_type, AF_version, seq_bait, Baits, compound, jax_cache_dir, log_path="./log_file/HInt.log") :
    """
    Run a single AlphaFold job on a specified GPU, monitor its completion, and report results.

    Parameters :
    ----------
    gpu_id : int
    interaction_file : str
    vram : float
    result_queue : multiprocessing.Queue
    Path_Database : str
    Path_Pickle_Feature : str
    interaction_type : str
    AF_version : str
    seq_bait : dict
    Baits : list
    compound : str
    jax_cache_dir : str
    log_path : str
    """
    env = os.environ.copy()
    
    env['JAX_COMPILATION_CACHE_DIR'] = str(jax_cache_dir)
    env['JAX_PERSISTENT_CACHE_MIN_COMPILE_TIME_SECS'] = '0'
    env['JAX_PERSISTENT_CACHE_MIN_ENTRY_SIZE_BYTES'] = '0'
    env['CUDA_VISIBLE_DEVICES'] = str(gpu_id)
    env['XLA_PYTHON_CLIENT_PREALLOCATE'] = 'false'
    env['TF_FORCE_UNIFIED_MEMORY'] = 'true'
    
    xla_flags = ['--xla_gpu_enable_triton_gemm=false']
    pre_ampere = False # V100 (compute capability 7.0): no AlphaFold3 Triton kernels (flash attention, custom fusions)
    if AF_version == "3" :
        try :
            pre_ampere = float(subprocess.check_output(["nvidia-smi", "--query-gpu=compute_cap", "--format=csv,noheader", "-i", str(gpu_id)], text=True).strip()) < 8.0
        except (subprocess.CalledProcessError, FileNotFoundError, ValueError) :
            pre_ampere = False
        if pre_ampere :
            xla_flags.append('--xla_disable_hlo_passes=custom-kernel-fusion-rewriter')
    env['XLA_FLAGS'] = " ".join(xla_flags + [os.environ.get('XLA_FLAGS', '')]).strip() # keep the flags of the environment

    if interaction_type == "PPI_int" or interaction_type == "Compounds" :
        prot_int = interaction_file.strip("\n").replace(";", "_and_")
    if interaction_type == "homo_int" :
        prot_int = interaction_file.strip("\n").replace(":", "_homo_")
        prot_int += "er"
    if interaction_type == "custom" :
        prot_int = interaction_file.strip("\n").replace(";", "_and_").replace(":", "_homo_")
        if "_homo_" in prot_int :
            nbr = prot_int.split("_homo_")[1].split("_")[0]
            prot_int = prot_int.replace(f"_{nbr}",f"_{nbr}er")
    prot_int = prot_int.replace(",","_")

    file_name = f"{interaction_type}_GPU_{prot_int}.txt"

    if interaction_type == "Compounds" : #Write json file to use AF3 native
        random_seed = random.randrange(2**32 - 1)
        sequences = []
        ligands = []
        i = -1
        for obj in interaction_file.strip("\n").split(";") :
            i += 1
            if "," in obj :
                obj = obj.split(",")[0]
            if obj in Baits : #it's protein
                with open(f"{Path_Pickle_Feature}/{obj}.a3m", "r") as a3m_f :
                    all_lines = a3m_f.read()
                sequences.append({
                    "protein": {
                        "id": string.ascii_uppercase[i],
                        "sequence": seq_bait[obj],
                        "unpairedMsa": all_lines,
                        "pairedMsa": all_lines,
                        "templates": []
                    }
                })

            else : # it's LIGAND (SMILES)
                ligands.append({
                    "ligand": {
                        "id": string.ascii_uppercase[i],
                        "smiles": compound
                    }
                })
        af3_input = {
        "name": prot_int,
        "dialect": "alphafold3",
        "version": 3,
        "modelSeeds": [random_seed],
        "sequences": sequences + ligands
        }
        file_name = file_name.replace(".txt", ".json")
        with open(f"result_{interaction_type}/{file_name}", "w") as f:
            json.dump(af3_input, f, indent=2)
    try :
        if interaction_type != "Compounds" :
            with open(f"result_{interaction_type}/{file_name}", "w") as f :
                f.write(interaction_file)

        if AF_version == "2" :
            cmd = (
                "run_multimer_jobs.py --mode=custom "
                "--num_cycle=3 "
                "--num_predictions_per_model=1 "
                "--compress_result_pickles=True "
                f"--output_path=./result_{interaction_type} "
                f"--data_dir={Path_Database} "
                f"--protein_lists=result_{interaction_type}/{file_name} "
                f"--monomer_objects_dir={Path_Pickle_Feature} "
                "--remove_keys_from_pickles=False "
            )
        if AF_version == "3" and interaction_type != "Compounds" :
            cmd = (
                "run_multimer_jobs.py --mode=custom "
                f"--output_path=./result_{interaction_type} "
                f"--data_dir={Path_Database} "
                f"--protein_lists=result_{interaction_type}/{file_name} "
                f"--monomer_objects_dir={Path_Pickle_Feature} "
                "--fold_backend=alphafold3 "
                "--use_ap_style=True "
                f"--jax_compilation_cache_dir={jax_cache_dir}"
            )
            if pre_ampere :
                cmd += " --flash_attention_implementation=xla"
        if AF_version == "3" and interaction_type == "Compounds" :
            cmd = (f"python ./alphafold3/run_alphafold.py --output_dir=./result_{interaction_type} --db_dir={Path_Database} --model_dir={Path_Database} --json_path=result_{interaction_type}/{file_name}")
            if pre_ampere :
                cmd += " --flash_attention_implementation=xla"
        logger.info(f"[GPU {gpu_id}] Starting {interaction_file}")
        
        with open(log_path, "a") as log_f :
            proc = subprocess.Popen(
                cmd,
                shell=True,
                env=env,
                preexec_fn=os.setsid,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                bufsize=1)

            for line in proc.stdout :
                #print(line, end="", flush=True)
                log_f.write(line)
                log_f.flush()

            while True :
                ret = proc.poll()
                if ret is not None :
                    if ret != 0 :
                        raise RuntimeError(f"Crash ({ret})")
                    break

                time.sleep(0.5)

        result_queue.put(("done", interaction_file, gpu_id, vram))
        os.remove(f"result_{interaction_type}/{file_name}")
        logger.info(f"[GPU {gpu_id}] Finished {interaction_file}")

    except KeyboardInterrupt :
        kill_hint_processes(proc)



def monitor_vram (GPU, stop_flag) :
    """
    Monitor VRAM usage for given GPUs every `interval` seconds.

    Parameters :
    ----------
    GPU : list
    stop_flag : multiprocessing.Event()
    """
    
    pynvml.nvmlInit()
    handles = {int(gpu): pynvml.nvmlDeviceGetHandleByIndex(int(gpu)) for gpu in GPU}

    try :
        while not stop_flag.is_set() :
            lines = []
            for gpu, handle in handles.items() :
                mem = pynvml.nvmlDeviceGetMemoryInfo(handle)
                used = (mem.used/ 1024**2) * 0.001
                total = (mem.total/ 1024**2) * 0.001
                pct = (used / total) * 100
                lines.append(f"GPU {gpu}: {used:.1f}/{total:.1f} GiB ({pct:.0f}%)")

            logger.info(" | ".join(lines))
            time.sleep(60)

    finally:
        pynvml.nvmlShutdown()


@staticmethod
def kill_hint_processes (proc) :
    """
    Kill all processes related to the current Python executable, typically used to terminate any remaining AlphaFold jobs after a KeyboardInterrupt (Ctrl+C).

    Parameters :
    ----------
    proc : subprocess obj
    """
    logger.info("Ctrl+C detected")
    try :
        os.killpg(os.getpgid(proc.pid), signal.SIGKILL) #kill all PID
    except ProcessLookupError :
        pass

def First_need_sorted (First_batch, need_msa, need_pkl) :
    """
    Update need_pkl according to the first batch.

    Parameters :
    ----------
    First_batch : tuple
    need_msa : list
    need_pkl : list

    Returns :
    ----------
    need_msa : list
    need_pkl : list
    first_need_pkl : list
    """
    first_need_pkl = []
    if First_batch != None :
        for inter in First_batch[0] :
            if ";" in inter :
                prots = inter.split(";")
                for prot in prots :
                    prot = prot.split(",")[0].split(":")[0]
                    if prot in need_msa :
                        first_need_pkl.append(prot)
                    if prot in need_pkl :
                        first_need_pkl.append(prot)
                        need_pkl.remove(prot)
            else :
                if inter in need_msa :
                    first_need_pkl.append(inter)
                if inter in need_pkl :
                    first_need_pkl.append(inter)
                    need_pkl.remove(inter)
    return(need_msa, need_pkl, first_need_pkl)
