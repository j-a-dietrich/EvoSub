import random
import numpy as np
from rdkit import Chem

from matchms.importing import load_from_mgf, load_from_msp
from tqdm import tqdm





def load_and_check_spectra(path_to_dataset):
    """loads a file and checks whether all required metadata is available"""

    if path_to_dataset.endswith(".msp"):
        loaded_specs = load_from_msp(path_to_dataset)
    elif path_to_dataset.endswith(".mgf"):
        loaded_specs = load_from_mgf(path_to_dataset)
    else:
        print("invalid filetype!")

    #for spec in loaded_specs:

    return loaded_specs

def check_presence(structure_info, spec, input_type="smarts"):
    if input_type == "smarts":
        mol = Chem.MolFromSmiles(spec.get("smiles"))
        smarts = [Chem.MolFromSmiles(s) for s in structure_info]
        return any(mol.HasSubstructMatch(s) for s in smarts)
    elif input_type == "compounds":
        c = spec.get("compound_name")
    elif input_type == "cas":
        c = spec.get("casno")
    elif input_type == "smiles":
        c = spec.get("smiles")
        return any(s == c for s in structure_info)

def create_fragment_space(loaded_specs, compounds, max_weight, min_weight, input_type="smarts", matches_only=True):
        
    fragment_space = set()
    
    specs = []
    smiles = []
    matching_specs = []
    matching_smiles = []
    for spec in tqdm(loaded_specs):
        peaks = spec.peaks.mz.round(2)

        if matches_only:
            if not check_presence(compounds, spec, input_type):
                continue
            specs.append(spec)
            smiles.append(spec.get("smiles"))
        else:
            specs.append(spec)
            smiles.append(spec.get("smiles"))
            if not check_presence(compounds, spec, input_type):
                continue
            
        fragment_space.update(peaks)
        matching_specs.append(spec)
        matching_smiles.append(spec.get("smiles"))
        
    return matching_specs, specs, [frag for frag in fragment_space if frag < max_weight and frag > min_weight], smiles, matching_smiles
        
    
def initialize_random_motifs(fragment_space, n_motifs=10, min_frags=2, max_frags=5):
    """step 1"""
    motifs = []
    for _ in range(n_motifs):
        possible_values = list(range(min_frags, max_frags + 1))
        n_frags = random.choice(possible_values)
        motif = random.sample(fragment_space, n_frags)
        motifs.append(motif)
    return motifs

from functools import lru_cache

def fitness_function(motifs, matching_smiles, smiles, specs, tp_base=2, fn_penalty=1, mass_weight=0, motif_weight=1):
    """step 2"""
    fitnesses = []
    for motif in motifs:
        fitness = 0
        for spec, smi in zip(specs, smiles):
            peaks = spec.peaks.mz.round(2)
            if set(motif).issubset(set(peaks)):
                mol = Chem.MolFromSmiles(smi)
                # it is a match
                if smi in matching_smiles: # use smiles after matching
                    fitness += (1 * tp_base) 
                    fitness += ((sum(motif)+1 / sum(motif)) * mass_weight)
                    fitness += ((len(motif)+1 / len(motif)) * motif_weight)
                else:
                    fitness -= (1 * fn_penalty)
        fitnesses.append(fitness)
    min_fitness = min(fitnesses)
    return np.array(fitnesses) + abs(min_fitness)


def get_elites(motifs, fitnesses, num_elites=1):
    sorted_motifs = sorted(zip(motifs, fitnesses), key=lambda x: x[1], reverse=True)
    elites = [motif for motif, fitness in sorted_motifs[:num_elites]]
    return elites


def roulette_wheel_selection(motifs, fitnesses):
    """step 3"""
    total_fitness = sum(fitnesses)
    pick = random.uniform(0, total_fitness)
    current = 0
    for i, motif in enumerate(motifs):
        current += fitnesses[i]
        if current >= pick:
            return motif

    
def one_point_crossover(parent_motif_1, parent_motif_2):
    """step 4"""
    length_child_motif = random.sample([len(parent_motif_1), len(parent_motif_2)], 1)[0]
    fragment_pool = list(set(parent_motif_1 + parent_motif_2))
    child_motif = random.sample(fragment_pool, length_child_motif)
    #n_frags = len(parent_motif_1)
    #crossover_point = random.randint(1, n_frags-1)
    #child_motif = parent_motif_1[:crossover_point] + parent_motif_2[crossover_point:]
    return list(set(child_motif))


def mutate(fragment_space, motif, mutation_rate=0.8, min_frags=1, max_frags=2):
    for i in range(len(motif)):
        if random.random() < mutation_rate:
            random_frag = random.sample(fragment_space, 1)[0]
            if random_frag not in motif:
                if random.random() > 0.5:
                    motif[i] = random_frag
                else:
                    motif.append(random_frag)
                
    return list(set(motif))


def delete(motif, deletion_rate=0.8, min_frags=1, max_frags=2): # not used at the moment
    for i in range(len(motif)):
        if random.random() < deletion_rate:
            if len(motif) > 1:
                del motif[i]
                return motif
            else:
                return motif       
    return motif

def final_results(self):
    best_index = max(range(len(self.motifs)), key=lambda i: self.fitnesses[i])
    best_motif = self.motifs[best_index]
    best_fit = self.fitnesses[best_index]

    return best_motif, best_fit

def run_evolution(
        filename,
        query_smiles,
        input_type,
        n_generations=500,
        n_motifs=100,
):
    precision = 2
    n_elites = 1
    best_motif_specs = []
    best_motifs = []

    loaded_specs = list(load_and_check_spectra(filename))
    matching_specs = loaded_specs
    len_loaded_specs = len(loaded_specs) 
    k = 0
    while (len_loaded_specs-len(loaded_specs)) != 1 and len(matching_specs)-(len_loaded_specs-len(loaded_specs))>5:
        k += 1
        if k == 5:
            break
        
        matching_specs, specs, fragment_space, smiles, matching_smiles = create_fragment_space(
            loaded_specs,
            query_smiles,
            input_type=input_type,
            max_weight=250,
            min_weight=60,
            matches_only=True
        )


        motifs = initialize_random_motifs(fragment_space, n_motifs=n_motifs, min_frags=2, max_frags=5)


        for i, gen in enumerate(range(n_generations)):
            
            fitnesses = fitness_function(motifs, matching_smiles, smiles, specs)
            elites = get_elites(motifs, fitnesses, num_elites=2)
            
            next_gen_motifs = []
            while len(next_gen_motifs) < (n_motifs - n_elites):
                p1 = roulette_wheel_selection(motifs, fitnesses)
                p2 = roulette_wheel_selection(motifs, fitnesses)

                child = one_point_crossover(p1, p2)
                child = mutate(fragment_space, child, mutation_rate=0.2)

                next_gen_motifs.append(child)
            
            next_gen_motifs.extend(elites)
            motifs = next_gen_motifs


        final_fitnesses = fitness_function(motifs, matching_smiles, smiles, specs)
        best_index = max(range(len(motifs)), key=lambda i: final_fitnesses[i])

        best_motif = motifs[best_index]
        best_fit = final_fitnesses[best_index]

        
        best_motif_smiles = []
        for spec in matching_specs:
            if set(best_motif).issubset(spec.peaks.mz.round(precision)):
                best_motif_specs.append(spec)
                best_motifs.append(best_motif)
                best_motif_smiles.append(spec.get("smiles"))

        spectra = []
        for spec in loaded_specs:
            smi = spec.get("smiles")
            if smi not in best_motif_smiles:
                spectra.append(spec)
        
        loaded_specs = spectra    
