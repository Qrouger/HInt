""" Create File_proteins object

    Author: Quentin Rouger
"""
import urllib.request
import re
from .Utils_HInt import *
import os
import copy
from rdkit import Chem,RDLogger

RDLogger.DisableLog('rdApp.*') #Disable RDKit warnings for SMILES parsing

class File_proteins() :
    """
    Manipulate and save the file that contains all proteins.
    """
    def __init__ (self, path_txt_file, baits, AF_version, Custom_interactions) :
        """
        Constructor :
        Set attributes for a single entry file.

        Parameters:
    	-----------
        path_txt_file : string
        baits : list
        AF_version : string (2 or 3)
        Custom_interactions : string
        """
        self.set_all_att(path_txt_file, baits, AF_version, Custom_interactions)

    def set_proteins_sequence_SP (self, new_protein_sequence) :
        """
        Sets a dict of all sequences with Signal peptide.
        
        Parameters:
        ----------
        new_protein_sequence = dictionary
        
        Returns:
        ----------
        """
        self.protein_sequence_SP = new_protein_sequence

    def set_proteins_sequence_no_SP (self, new_protein_sequence) :
        """
        Sets a dict of all sequences without Signal peptide and set a length dict.
        
        Parameters:
        ----------
        new_protein_sequence = dictionary
        
        Returns:
        ----------
        """
        self.protein_sequence_no_SP = new_protein_sequence
        self.find_prot_length(new_protein_sequence)

    def set_proteins (self, new_protein) :
        """
        Sets a list of all proteins.
        
        Parameters:
        ----------
        new_protein = list
        
        Returns:
        ----------
        """
        self.protein = new_protein

    def set_file_name (self, filename) :
        """
        Sets new filename for the txt file.
        
        Parameters:
        ----------
        filename = string
        
        Returns:
        ----------
        """
        self.file_name = filename

    def set_length_prot (self, length_prot) :
        """
        Sets length of all proteins.
        
        Parameters:
        ----------
        length_prot = dictionary
        
        Returns:
        ----------
        """
        self.length_prot = length_prot
    
    def set_result_dict (self, result_dict) :
        """
        Sets dict who will contains all results.
        
        Parameters:
        ----------
        result_dict = dict
        
        Returns:
        ----------
        """
        self.result_dict = result_dict
    
    def set_possible_prey (self, possible_prey) :
        """
        Sets list of all possible prey.
        
        Parameters:
        ----------
        possible_prey : list
        
        Returns:
        ----------
        """
        self.possible_prey = possible_prey

    def set_deeploc (self, deeploc) :
        """
        Sets a dict of all DeepLoc results.
        
        Parameters:
        ----------
        deeploc : dictionary
        
        Returns:
        ----------
        """
        self.deeploc = deeploc

    def set_int_score (self, int_score) :
        """
        Sets a dict of interaction score.
        
        Parameters:
        ----------
        int_score : dictionary
        
        Returns:
        ----------
        """
        self.int_score = int_score

    def set_homo_score (self, homo_score) :
        """
        Sets a dict of homo-oligomer score.
        
        Parameters:
        ----------
        homo_score : dictionary
        
        Returns:
        ----------
        """
        self.homo_score = homo_score


    def set_prot_SP (self, dict_SP) :
        """
        Sets a dict indicating whether each protein has a signal peptide (SP) or not.
        
        Parameters:
        ----------
        int_score : dictionary
        
        Returns:
        ----------
        """
        self.prot_SP = dict_SP

    def set_uniprot_prot (self, list_uniprot) :
        """
        Sets a list of protein set with uniprotID.
        
        Parameters:
        ----------
        list_uniprot : list
        
        Returns:
        ----------
        """
        self.list_uniprot = list_uniprot
    
    def set_compounds (self, compounds) :
        """
        Set a dict of compounds. Key of the dict is name of the compound and the value is the smile.
        
        Parameters:
        ----------
        compounds : dict

        Returns:
        ----------
        """
        self.compounds = compounds

    def set_time_dict (self, time_dict) :
        """
        Set a dict of differents step timing. Key of the dict is step and the value list of number of prey and time.
        
        Parameters:
        ----------
        time_dict : dict

        Returns:
        ----------
        """
        self.time_dict = time_dict

    def get_proteins_sequence_SP (self) :
        """
        Return the new amino acid sequence dictionary with SP.
        
        Parameters:
        ----------
        
        Returns:
        ----------
        proteins_sequence : dictionary
        """
        return self.protein_sequence_SP

    def get_proteins_sequence_no_SP (self) :
        """
        Return the new amino acid sequence dictionary without SP.
        
        Parameters:
        ----------
        
        Returns:
        ----------
        proteins_sequence : dictionary
        """
        return self.protein_sequence_no_SP

    def get_proteins (self) :
        """
        Return the new proteins name list.
        
        Parameters:
        ----------
        
        Returns:
        ----------
        protein : list
        """
        return self.protein
    
    def get_file_name (self) :
        """
        Return the name of the file.
        
        Parameters:
        ----------
        
        Returns:
        ----------
        file_name : string
        """
        return self.file_name
    
    def get_length_prot (self) :
        """
        Return the length of proteins.
        
        Parameters:
        ----------
        
        Returns:
        ----------
        length_prot : dictionary
        """
        return self.length_prot

    def get_result_dict (self) :
        """
        Return new result dict.
        
        Parameters:
        ----------
        
        Returns:
        ----------
        result_dict : dict
        """
        return self.result_dict

    def get_possible_prey (self) :
        """
        Return list of all possible prey.
        
        Parameters:
        ----------
        
        Returns:
        ----------
        possible_prey : list
        """
        return self.possible_prey
    
    def get_deeploc (self) :
        """
        Return the DeepLoc result dict.
        
        Parameters:
        ----------
        
        Returns:
        ----------
        deeploc : dictionary
        """
        return self.deeploc
    
    def get_int_score (self) :
        """
        Return the interaction result dict.
        
        Parameters:
        ----------
        
        Returns:
        ----------
        int_score : dictionary
        """
        return self.int_score
    
    def get_homo_score (self) :
        """
        Return the homo-oligomer result dict.
        
        Parameters:
        ----------
        
        Returns:
        ----------
        homo_score : dictionary
        """
        return self.homo_score

    def get_prot_SP (self) :
        """
        Return a dict indicating whether each protein has a signal peptide (SP) or not.
        
        Parameters:
        ----------
        
        Returns:
        ----------
        int_score : dictionary
        """
        return self.prot_SP

    def get_uniprot_prot (self) :
        """
        Return a list of protein set with uniprotID.
        
        Parameters:
        ----------
        
        Returns:
        ----------
        list_uniprot : list
        """
        return self.list_uniprot

    def get_compounds (self) :
        """
        Return a dict of compounds.
        
        Parameters:
        ----------
        
        Returns:
        ----------
        compounds : dict
        """
        return self.compounds
    
    def get_time_dict (self) :
        """
        Return a dict of timings.
        
        Parameters:
        ----------

        Returns:
        ----------
        time_dict : dict
        """
        return self.time_dict



### Generating of features and pre-file to run multimer

    def set_all_att (self, path_txt, baits, AF_version, Custom_interactions) :
        """
        Initialize and populate all attributes from a protein input text file.

        This method parses a text file containing protein identifiers and/or FASTA sequences, cleans NCBI-formatted headers, validates protein uniqueness,
        checks sequence validity, and initializes all internal data structures required for downstream analyses.

        The input file may contain :
        - Comma-separated protein identifiers
        - FASTA-formatted protein sequences
        - NCBI-style headers, which are automatically cleaned and normalized

        Parameters :
        ----------
        path_txt : string
        baits : list
        AF_version : string (2 or 3)
        Custom_interactions : string

        Notes :
        ----------
        - Protein identifiers are converted to uppercase for consistency.
        - FASTA headers are simplified by extracting protein identifiers from NCBI annotations.
        - Sequences containing non-standard amino acids are rejected to ensure compatibility with MSA generation and peptid signal.
        """
        new_proteins = list()
        new_compounds = dict()
        uniprot_prot = list()
        sequence_SP = dict()
        result_dict = dict()
        prot_SP = dict()
        already_fasta = dict()
        int_score = dict()
        homo_score = dict()
        time_dict = dict()
        save_prot = ""
        list_new_prot_name = list()
        with open(path_txt,"r") as check_f : #clean ncbi file
            new_fasta = str()
            for line in check_f :
                if line[0] == ">" and "|" in line :
                    scrap_name = line.split("|")[1]
                    if scrap_name in list_new_prot_name :
                        for i in range(1,100) :
                            new_name = scrap_name + "_" + str(i)
                            if new_name not in list_new_prot_name :
                                scrap_name = new_name
                                break
                    new_fasta += ">" + scrap_name + "\n"
                elif line[0] == ">" and  "[protein_id=" in line or "[locus_tag=" in line or "[gbkey=" in line : #clean ncbi file
                    scrap_name = line.split(" ")[1].split("=")[1][0:len(line.split(" ")[1].split("=")[1])-1].replace("(","").replace(")","").replace("-","_")
                    if scrap_name in list_new_prot_name :
                        for i in range(1,100) :
                            new_name = scrap_name + "_" + str(i)
                            if new_name not in list_new_prot_name :
                                scrap_name = new_name
                                break
                    new_fasta += ">" + scrap_name + "\n"
                    list_new_prot_name.append(scrap_name)
                elif line[0] == ">" and " " in line :
                    scrap_name = line.split(" ")[0][1:].replace("(","").replace(")","").replace("-","_")
                    if "|" in scrap_name :
                        scrap_name = scrap_name.split("|")[1]
                    new_fasta += ">" + scrap_name + "\n"
                    list_new_prot_name.append(scrap_name)
                else :
                    new_fasta += line.replace("*", "").replace("-","")
        with open(path_txt,"w") as w_file :
            w_file.write(new_fasta)
        with open(path_txt,"r") as in_file :
            for line in in_file :
                if "," in str(line) or (line[0] != ">" and save_prot == "" and line.strip() != "") :
                    save_prot = ""
                    new_line = (line.strip().split(","))
                    for prot in new_line :
                        clean_prot = prot.upper().strip()
                        compound_name = ""
                        mol = None
                        if ":" in clean_prot : #compounds set up
                            compound_name = clean_prot.split(":")[0]
                            smile = clean_prot.split(":")[1]
                            smile = smile.replace("CL","Cl")
                            smile = smile.replace("BR","Br")
                            smile = smile.replace("FL","Fl") #Clean smile
                            mol = Chem.MolFromSmiles(smile) #check if the line is a SMILES code
                        if clean_prot in new_proteins or compound_name in new_compounds.values() :
                            raise ValueError(f"Protein {clean_prot} is duplicated in the input file.")
                        else :
                            if mol is not None :
                                if ":" not in clean_prot :
                                    raise ValueError(f"Missing compound name for {clean_prot}. Compounds should be in the format 'CompoundName:SMILES'.")
                                else :
                                    mol_with_H = Chem.AddHs(mol) #Add explicit hydrogens to the molecule to ensure accurate SMILES representation
                                    smiles_H = Chem.MolToSmiles(mol_with_H)
                                    new_compounds[compound_name] = smiles_H
                                    result_dict[compound_name] = dict()
                                    int_score[compound_name] = dict()
                            else :
                                new_proteins.append(clean_prot)
                                uniprot_prot.append(clean_prot)
                        result_dict[clean_prot] = dict()
                        int_score[clean_prot] = dict()
                        homo_score[clean_prot] = dict()
                elif line[0] == ">" :
                    save_prot = line[1:len(line)].strip("\n").strip(" ")
                    if save_prot in new_proteins :
                        raise ValueError(f"Protein {save_prot} is duplicated in the input file.")
                    else :
                        new_proteins.append(save_prot)
                    already_fasta[save_prot] = str()
                    sequence_SP[save_prot] = ""
                    result_dict[save_prot] = dict()
                    int_score[save_prot] = dict()
                    homo_score[save_prot] = dict()
                elif len(line) > 1 and save_prot != "" :
                    for aa in ["O", "B", "Z", "J", "U"] : #"X"
                        if aa in line.strip("\n") :
                            if aa == "U" :
                                line = line.replace("U","X")
                            else :
                                raise ValueError(f"Sequence {save_prot} contains {aa}.")
                    sequence_SP[save_prot] = sequence_SP[save_prot] + line.strip("\n").strip("\t").replace(" ","").replace("-","_")
        if new_compounds != {} :
            if AF_version != "3" : 
                raise ValueError("Compounds screening need AlphaFold3.")
            for protein in new_proteins :
                if protein not in baits :
                    raise ValueError("HInt doesn't allow to screen compounds and proteins. Please remove no bait protein from the input file.")
                
        if Custom_interactions != "" :
            with open(Custom_interactions,"r") as custom_file :
                custom_prots = list()
                for line in custom_file :
                    if "," in line :
                        raise ValueError("Custom interactions file should be a list of proteins separated by semicolons, not commas.")
                    
                    prots = line.strip("").strip().split(";")
                    for prot in prots :
                        prot = prot.split("(")[0].split(":")[0].strip()
                        if prot and prot not in custom_prots :
                            custom_prots.append(prot)
                    int_file = line.replace("(", ",").replace(")", "").replace(";", "_and_").replace(",", "_").replace(":", "_homo_").strip("\n")
                    if "_homo_" in int_file :
                        nbr = int_file.split("_homo_")[1].split("_")[0]
                        int_file = int_file.replace(f"_{nbr}",f"_{nbr}er")
                    if int_file in int_score.keys() :
                        raise ValueError(f"Duplicate custom interactions in {Custom_interactions}, please remove one {line}")
                    if int_file : #remove empty line
                        int_score[int_file] = dict()
                        result_dict[int_file] = dict()
            if not set(custom_prots).issubset(new_proteins) :
                raise ValueError(f"Custom interactions file contains proteins not present in the input file. {list(set(custom_prots) - set(new_proteins))} are missing in the input file.")
        self.set_time_dict(time_dict)
        self.set_compounds(new_compounds)
        self.set_uniprot_prot(uniprot_prot)
        self.set_file_name(path_txt)
        self.set_proteins(new_proteins)
        self.set_possible_prey(new_proteins)
        self.set_proteins_sequence_SP(sequence_SP)
        self.set_int_score(int_score)
        self.set_homo_score(homo_score)
        self.set_result_dict(result_dict)
        self.set_prot_SP(prot_SP)

    def check_save_dict (self, Path_Pickle_Feature) :
        """
        Inspect previously saved computation states and determine missing features for each protein.

        This method compares the current protein set and sequences with the persistent save dictionary (save_dict.pkl) in order to identify which
        computational steps must be recomputed. It verifies the presence and consistency of :
        - Multiple sequence alignments (MSA, .a3m files)
        - Feature pickle files (.pkl)
        - DeepLoc subcellular localization predictions
        - Signal peptide annotations
        - Interaction scores

        Parameters :
        ----------
        Path_Pickle_Feature : str
        
        Returns :
        ----------
        need_msa : list
        need_pkl : list
        need_DeepLoc : list

        Notes :
        ----------
        - Sequence mismatches between MSAs and cached data trigger a full reset for the affected protein.
        - Interaction scores are invalidated if the corresponding structural models are missing.
        - UniProt sequences are retrieved using the API and cleaned to remove formatting artifacts.
        - The save dictionary is always updated at the end of the procedure.
        """
        need_msa = list()
        need_pkl = list()
        need_DeepLoc = list()
        protein_sequence_no_SP = dict()
        deeploc_prot = dict()
        prot_SP = dict()
        int_score = self.get_int_score()
        homo_score = self.get_homo_score()
        result_dict = self.get_result_dict()

        sequences_SP = self.get_proteins_sequence_SP()
        proteins = self.get_proteins()

        if os.path.isfile('log_file/save_dict.pkl') == True :
            with open('log_file/save_dict.pkl', 'rb') as save_dict :
                all_info = pickle.load(save_dict)
            deeploc_prot = copy.deepcopy(all_info["deeploc"])
            protein_sequence_no_SP = copy.deepcopy(all_info["sequence_no_SP"])
            int_score.update(copy.deepcopy(all_info["int_score"]))
            homo_score.update(copy.deepcopy(all_info["homo_score"]))
            prot_SP = copy.deepcopy(all_info["Signal_peptide"])
            to_fetch = [p for p in dict.fromkeys(proteins)
            if p not in all_info["sequence_SP"] and p not in sequences_SP]

            fetched = dict()
            if to_fetch :
                fetched = self.fetch_uniprot_sequences(to_fetch)
                missing = set(to_fetch) - set(fetched)
                if missing :
                    raise Exception(f"{sorted(missing)} are not compliant UniprotIDs")
            for protein in proteins :
                result_dict[protein] = dict()
                if protein in deeploc_prot.keys() : #if protein in deeploc of save dict
                    result_dict[protein]["DeepLoc"] = deeploc_prot[protein]
                if protein in prot_SP.keys() : #if protein in SP of save dict
                    result_dict[protein]["Signal_peptide"] = prot_SP[protein]
                if protein in all_info["sequence_SP"].keys() : #if protein in sequence_SP of save dict
                    if protein in sequences_SP.keys() : #check if two sequence match
                        if sequences_SP[protein] != all_info["sequence_SP"][protein] : #if not match, remove MSA files and start at zero
                            cmd = f"rm -rf {Path_Pickle_Feature}/*{protein}*"
                            cmd2 = f"rm -rf ./result_PPI_int/*{protein}*"
                            cmd3 = f"rm -rf ./result_homo_int/*{protein}*"
                            os.system(cmd)
                            os.system(cmd2)
                            os.system(cmd3)
                            need_msa.append(protein)
                            need_DeepLoc.append(protein)
                            int_score[protein] = dict() #remove int score
                            homo_score[protein] = dict()
                        else : #sequences match, set all arguments
                            sequences_SP[protein] = all_info["sequence_SP"][protein]
                            if protein not in all_info["sequence_no_SP"].keys() :
                                need_msa.append(protein)
                            if protein not in all_info["deeploc"].keys() :
                                need_DeepLoc.append(protein)

                    else : #protein not in fasta format, so UniprotID is good
                        if protein in all_info["sequence_SP"].keys() :
                            sequences_SP[protein] = all_info["sequence_SP"][protein]
                        if protein not in all_info["sequence_no_SP"].keys() :
                            need_msa.append(protein)
                        if protein not in all_info["deeploc"].keys() :
                            need_DeepLoc.append(protein)

                if protein not in all_info["sequence_SP"].keys() :
                    if protein not in sequences_SP.keys() :  # protein needs sequence from UniProt (already fetched above)
                        sequences_SP[protein] = fetched[protein]
                        need_DeepLoc.append(protein)  # add of new protein in txt file
                        need_msa.append(protein)
                    else : #protein in fasta format, who don't have sequence without SP and DeepLoc
                        need_DeepLoc.append(protein)
                        need_msa.append(protein)

                if os.path.isfile(f"{Path_Pickle_Feature}/{protein}.a3m") == False and protein not in need_msa : #proteins without msa
                    need_msa.append(protein)
                    cmd = f"rm -rf {Path_Pickle_Feature}/*{protein}*" #remove residue files
                    os.system(cmd)
                    #int_score[protein] = dict() #remove int score
                    #homo_score[protein] = dict()
                if os.path.isfile(f"{Path_Pickle_Feature}/{protein}.pkl") == False and os.path.isfile(f"{Path_Pickle_Feature}/{protein}.a3m") == True : #proteins with msa without pkl file
                    need_pkl.append(protein)
                if os.path.isfile(f"{Path_Pickle_Feature}/{protein}.a3m") == True and protein not in need_msa : #check sequence in msa file match with save dict
                    with open(f"{Path_Pickle_Feature}/{protein}.a3m","r") as msa_file :
                        index = 0
                        for line in msa_file :
                            if index == 1 :
                                msa_seq = line.strip("\n")
                                break
                            if line[0] == ">" :
                                index += 1
                    if index == 0 : #empty msa file, so remove it and start at zero
                        cmd = f"rm -rf {Path_Pickle_Feature}/*{protein}*"
                        os.system(cmd)
                        need_msa.append(protein)
                        int_score[protein] = dict() #remove int score
                    elif msa_seq != all_info["sequence_no_SP"][protein] and index == 1 : #if not match, remove pkl file and start at zero
                        cmd = f"rm -rf {Path_Pickle_Feature}/*{protein}*"
                        os.system(cmd)
                        need_msa.append(protein)
                        need_DeepLoc.append(protein)
                        int_score[protein] = dict() #remove int score

            #Check if save score interaction are still valid or delete it
            for protein in all_info["int_score"].keys() :
                for key in all_info["int_score"][protein].keys() :
                    if "vs" in key :
                        bait = key.split(f"iQ_score_vs_")[1]
                        if not glob.glob(f"./result_PPI_int/{bait}_and_{protein}/*ranked_0*") and not glob.glob(f"./result_PPI_int/{protein}_and_{bait}/*ranked_0*") : #if no model for this interaction, remove score
                            if f"iQ_score_vs_{bait}" in int_score[protein].keys() :
                                del int_score[protein][f"iQ_score_vs_{bait}"]
                    else : #custom
                        if not glob.glob(f"./result_custom/{protein}/*ranked_0*") :
                            if "iQ_score/hiQ_score" in int_score[protein].keys() :
                                del int_score[protein]["iQ_score/hiQ_score"]
            #Check if save homo score interaction are valid 
            for protein in all_info["homo_score"].keys() :
                for key in all_info["homo_score"][protein].keys() :
                    oligo = key.split("_")[-1]
                    if not glob.glob(f"./result_homo_int/{protein}_homo_{oligo}/*ranked_0*") : #if no model for this interaction, remove score
                        if key in homo_score[protein].keys() :
                            del homo_score[protein][key]

        else : #no save dict, so check if protein have MSA or pkl
            for protein in proteins :
                if protein not in sequences_SP.keys() : #if protein need sequence in Uniprot
                # 1. list proteins that need a sequence
                    to_fetch = [p for p in proteins
                                if p not in sequences_SP.keys()]
                    # 2. fetch them all at once
                    if to_fetch:
                        fetched = self.fetch_uniprot_sequences(to_fetch)
                        missing = set(to_fetch) - set(fetched)
                        if missing:
                            raise Exception(f"{sorted(missing)} are not compliant UniprotIDs")

                        # 3. same bookkeeping as before
                        for protein in to_fetch:
                            sequences_SP[protein] = fetched[protein]
                            need_DeepLoc.append(protein)
                            need_msa.append(protein)
                    
                if os.path.isfile(f"{Path_Pickle_Feature}/{protein}.a3m") == False : #proteins without msa
                    cmd = f"rm -rf {Path_Pickle_Feature}/*{protein}*" #remove residue files
                    os.system(cmd)
                if os.path.isfile(f"{Path_Pickle_Feature}/{protein}.pkl") == False and os.path.isfile(f"{Path_Pickle_Feature}/{protein}.a3m") == True : #proteins with msa without pkl file
                    need_pkl.append(protein)
                    
                need_msa.append(protein) #make SignalP and DeepLoc for all proteins, too create the save dict
                need_DeepLoc.append(protein)
        self.set_prot_SP(prot_SP)
        self.set_result_dict(result_dict)
        self.set_deeploc(deeploc_prot)
        self.set_proteins_sequence_no_SP(protein_sequence_no_SP)
        self.set_proteins_sequence_SP(sequences_SP)
        self.set_int_score(int_score)
        self.set_homo_score(homo_score)
        self.Make_save_dict() #Save modification of the save dict
        return need_msa, need_pkl, need_DeepLoc


    def fetch_uniprot_sequences(self, accessions, chunk_size=100, max_tries=5) :
        """
        Fetch sequences from UniProt in batches. Returns {accession: sequence}.
        
        Parameters :
        ----------
        accessions : str
        chunk_size : int
        max_tries : int
        
        Returns :
        ----------
        sequences : dict
        """
        sequences = dict()
        for i in range(0, len(accessions), chunk_size) :
            chunk = accessions[i:i + chunk_size]
            url = "https://rest.uniprot.org/uniprotkb/accessions?format=fasta&accessions=" + ",".join(chunk)
            logger.info(f"Search sequences for {len(chunk)} proteins ({chunk[0]} ... {chunk[-1]})")

            for essai in range(max_tries):
                try:
                    with urllib.request.urlopen(url, timeout=120) as resp :
                        fasta = resp.read().decode()
                    break
                except urllib.error.HTTPError as e:
                    if e.code in (429, 500, 502, 503, 504) and essai < max_tries - 1 :
                        wait = int(e.headers.get("Retry-After", 30 * (essai + 1)))
                        logger.warning(f"Uniprot {e.code}, retry in {wait}s")
                        time.sleep(wait)
                    else:
                        raise Exception(f"Uniprot error {e.code} for {chunk}") from e
                except (urllib.error.URLError, TimeoutError) as e :
                    if essai < max_tries - 1 :
                        time.sleep(30 * (essai + 1))
                    else:
                        raise Exception(f"Uniprot unreachable : {e}") from e

            # parse multi-FASTA: ">sp|P04275|VWF_HUMAN ..." -> "P04275"
            acc = None
            for line in fasta.splitlines() :
                if line.startswith(">") :
                    acc = line.split("|")[1]
                    sequences[acc] = ""
                elif acc :
                    sequences[acc] += line.strip()

            time.sleep(1)
        return sequences

    def Make_save_dict (self) :
        """
        Save all relevant intermediate results into a pickle file in order to avoid recomputing completed steps in future runs.
        """
        pkl_dict = dict()
        pkl_dict["sequence_SP"] = self.get_proteins_sequence_SP()
        pkl_dict["sequence_no_SP"] = self.get_proteins_sequence_no_SP()
        pkl_dict["deeploc"] = self.get_deeploc()
        pkl_dict["int_score"] = self.get_int_score()
        pkl_dict["homo_score"] = self.get_homo_score()
        pkl_dict["Signal_peptide"] = self.get_prot_SP()
        with open('log_file/save_dict.pkl', 'wb') as out_file :
            pickle.dump(pkl_dict, out_file)

    def find_prot_length (self, prot_dict = None) :
        """
        Compute and store the length (number of amino acids) of each protein based on sequences without signal peptides.

        Parameters :
        ----------
        prot_dict = dict or None
        """
        if prot_dict == None :
            proteins = self.get_proteins()
        else :
            proteins = prot_dict
        sequences = self.get_proteins_sequence_no_SP()
        length_prot = dict()
        for protein in proteins :
            length_prot[protein] = len(sequences[protein])
        self.set_length_prot(length_prot)


    def create_fasta_file (self, with_SP, need_msa=[], need_pkl=[]) :
        """
        Generate FASTA files for proteins requiring MSA or pkl generation.

        Parameters :
        ----------
        with_SP : boolean
        need_msa : list
        need_pkl : list
        """
        line_msa = str()
        sequences_SP = self.get_proteins_sequence_SP()
        sequences_no_SP = self.get_proteins_sequence_no_SP()
        file_name = self.get_file_name().split("/")[-1]
        ext_f = "." + file_name.split(".")[-1]
        file_msa = file_name.replace(ext_f,"_msa.fasta")
        file_pkl = file_name.replace(ext_f,"_pkl.fasta")
        if os.path.isfile(f"log_file/{file_msa}") == True :
            os.remove(f"log_file/{file_msa}")
        if os.path.isfile(f"log_file/{file_pkl}") == True :
            os.remove(f"log_file/{file_pkl}")
        
        if len(need_msa) != 0 :
            if with_SP == True :
                sequences = sequences_SP
            if with_SP == False :
                sequences = sequences_no_SP
            for protein in need_msa :
                line_msa += ">" + protein + "\n" + sequences[protein] + "\n"
            with open(f"log_file/{file_msa}","w") as f_msa :
                f_msa.write(line_msa)
        line_pkl = str()
        if len(need_pkl) != 0 :
            for protein in need_pkl :
                line_pkl += ">" + protein + "\n" + sequences_no_SP[protein] + "\n"
            with open(f"log_file/{file_pkl}","w") as f_pkl :
                f_pkl.write(line_pkl)

