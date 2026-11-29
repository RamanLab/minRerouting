# minRerouting

[![Paper](https://img.shields.io/badge/npj_Systems_Biology_and_Applications-10.1038%2Fs41540--024--00426--5-2ea44f)](https://doi.org/10.1038/s41540-024-00426-5) [![Project page](https://img.shields.io/badge/Project_page-ramanlab.github.io-ee2128)](https://ramanlab.github.io/software/minrerouting/) [![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
Package to understand the compensatory mechanisms performing similar metabolic functions through analysis of Synthetic Lethals

# Alternate Routes in Networks
The rerouting of the reaction fluxes upon deletion of genes/reactions in the metabolic network is non-trivial and involves complex structrues. This package helps to identify minimal rerouting corresponding to synthetic lethal pairs using constraint based tools.   

![Workflow for analysis of synthetic lethals](docs/workflow.jpg)

# Steps in analysis
1. Get FastSL toolbox from https://github.com/RamanLab/FastSL

2. Run FastSL on COBRA model/s object to identify synthetic lethal pairs for given models.
Here we explain the example of some of the models of pathogenic organims downloaded from BIGG database. Exchange reactions are exluded from the analysis to focus on intracellular properties of metabolic networks
	```Matlab 
	addpath('core')
	
	% Recommneded to rename model.mat file to modelNames.mat file
	model_names = {'iIT341', 'iML1515', 'iNJ661', 'iPC815', 'iYL1228', 'STM_v1_0', 'e_coli_core', 'iJO1366', 'iSSON_1240'};
	% model_names = {'iML1515'};
	% path_to_models = {'examples/iIT341/', 'examples/iML1515/', 'examples/iNJ661/','examples/iPC815/', 'examples/iYL1228/', 'examples/STM_v1_0/', 'examples/e_coli_core/', 'examples/iJO1366', 'examples/iSSON_1240'};
	path_to_models = {'examples/iML1515/'};
	
	% 2 for double lethals and 3 for triple lethals
	Castle = getFastSL(model_names, path_to_models, 2);
	``` 
	`Castle.data` has models, SLs, modelNames  
	To Do: modify for without fastSL run in cases where SL are identified 

3. Run minRerouting
	```Matlab 
	% Run multiMinRerouting for 1 norm solution
	Castle = multiMinRerouting(Castle, 'one')
	``` 

4. Comparitive analysis synthetic lethals 
	Use Castle input Struct to run compareLethals
	```Matlab 
	Castle = compareLethals(Castle, 2);
	```
	Castle.data with new fields:  
	- `lethStatus`    
	- `lethCount`    
	- `all_rxns`   
	- `core` (Single, Double, Nonessential, Single_to_double)  
	- `simTable`  (SingleCnt, Single.rxns)   
	
	To Do: modify for TL compare

	```Matlab
	[Castle, lethPair] = compareModelsPairwise(Castle, model1, model2)
	```
	To Do : Need to finish

5. Save the output data in xls
	Use Castle structure to save output data in xls format
	```Matlab
	get_output_castle(Castle_l1, 'examples/L1_minimal')
	get_output_castle(Castle_l2, 'examples/L2_minimal')
	```
6. pFBA Analysis
	```Matlab
	pfba_analysis(model_names, path_to_models)
	``` 

7. PSL/RSL Analysis
	```Matlab
	psl_rsl_analysis(model_names, path_to_models)
	```

## Citation

If you use minRerouting in your work, please cite:

> Sowmya Manojna Narasimha, Tanisha Malpani, Omkar S. Mohite, J. Saketha Nath, Karthik Raman (2024). Understanding flux switching in metabolic networks through an analysis of synthetic lethals. *npj Systems Biology and Applications* **10**:104. [doi:10.1038/s41540-024-00426-5](https://doi.org/10.1038/s41540-024-00426-5)

```bibtex
@article{Narasimha2024Understanding,
  author  = {Sowmya Manojna Narasimha and Tanisha Malpani and Omkar S. Mohite and J. Saketha Nath and Karthik Raman},
  title   = {Understanding flux switching in metabolic networks through an analysis of synthetic lethals},
  journal = {npj Systems Biology and Applications},
  year    = {2024},
  volume  = {10},
  pages   = {104},
  doi     = {10.1038/s41540-024-00426-5}
}
```

## Learn more

- **Project page:** [ramanlab.github.io/software/minrerouting](https://ramanlab.github.io/software/minrerouting/): an overview, how others have used it, and related publications
- **Lab:** [Computational Systems Biology Lab, IIT Madras](https://ramanlab.github.io/)

## License

Released under the [MIT License](LICENSE).
