# 🧬 EvoSub 

Evo(lutionary) Sub(structure) is a tool to mine MS/MS patterns for given substructures. Users can input a substructure of interest and the tool returns a matching MS/MS pattern.

![image](imgs/EvoSub_algorithm.jpg)

## ✨ Why use EvoSub?
🌚 Easy to use! - EvoSub ships also with an easy to use and install graphical interface with integrated molecular drawer to define substructures.

🛟 Also for underrepresented substructures - The evolutionary algorithm will always return a good MS/MS for the given substructure <br>(🚨obviously: garbage in garbage out)

🔍 Structural insights - Understand what fragments and losses are specific for your substructure of interest.

## 🚀 Quickstart

### Installation

```bash
git clone https://github.com/j-a-dietrich/EvoSub
cd EvoSub
pip install -r requirements
```

### Run app

```bash
streamlit run app_fast.py
```
App will open automatically in your browser

![image](imgs/EvoSub_app_sharpened.png)

### Run script (in jupyter-notebook)

```bash
pip install jupyter notebook
jupyter-notebook
```

```python
from evosub_fast import run_evolution
filename = "pesticides.mgf"
smiles_list = "SP(O)(O)=O"
input_type = "SMARTS"

best_motif_specs, best_motifs, _, _, final_fitness = run_evolution(
      filename,
      smiles_list,
      input_type,
      n_generations=500,
      n_motifs=100,
      max_iterations=1,
      min_compounds=1,
      tp_base=27,
      fp_penalty=4,
      motif_weight=0.001,
      frag_input=True,
      loss_input=True,
      max_weight=250,
      min_weight=50,
      precision=2,
      count_threshold=1,
      n_elites=2,
      progress_callback=None,
)
```



## 📬 Get in Touch

💡 Questions, ideas, or contributions? Open an issue.

---

## 📚 Citation
If you use Spectral Alerts in your research, please cite our work:

coming soon