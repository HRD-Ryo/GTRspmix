# GTRspmix
**GTRspmix** is a protein mixture model with multiple exchangeability matrices (GTRs) and profiles.  
Profiles are clustered into several groups. Then each group has own GTR matrix.

Details are shown in our paper. Please cite it if you find this useful.  

> **Ryo Harada _et al._ (2026). GTRspmix: Capturing Heterogeneity of Exchangeability Across Sites to Improve Protein Phylogenetics.** _bioRxiv_. [doi.org/10.64898/2026.06.18.729217](https://doi.org/10.64898/2026.06.18.729217)

**Note**:
- If you only wish to perform phylogenetic inference using our pre-trained empirical GTRspmix models (e.g., `S28pfamC60+G4`), you do not need to run this training script; these models are directly available in **IQ-TREE v3.1.3** and later.
- We are planning to update these scripts to use an exact EM algorithm instead of the soft-partitioning approximation, and to implement native GTRspmix estimation directly in IQ-TREE.

---


## Table of Contents
1. [Overview](#1-overview)
2. [Dependencies & Installation](#2-dependencies--installation)
3. [Usage Guide](#3-usage-guide)
    - [Preparation](#31-preparation)
    - [Choose your running mode](#32-choose-your-running-mode)
    - [Select Parameters to be Optimized](#33-select-parameters-to-be-optimized)
4. [Core Output Files](#4-core-output-files)
5. [Command-Line Options](#5-command-line-options)
6. [Command Examples](#6-command-examples)
7. [Licence](#7-licence)


## 1. Overview
This script iteratively optimizes GTRspmix model parameters by repeating specific steps (EM approximation). Use `--opt-gtr` and/or `--opt-profile-FO`/`--opt-profile-F` to enable the corresponding optimization phases.

Each iteration consists of two main phases. Each phase is only executed if its corresponding flag is enabled.

| Phase | Step | Optimized params | Fixed params | Required flags |
|:--:|:--:|:--:|:--:|:--:|
| GTR Optimization | 1 | $\theta$ | GTR, Profile | `--opt-gtr` |
|  | 2 | GTR | $\theta$, Profile | `--opt-gtr` |
| Profile Optimization | 3 | $\theta$ | GTR, Profile | `--opt-profile-FO` or `--opt-profile-F` |
|  | 4 | Profile | $\theta$, GTR | `--opt-profile-FO` or `--opt-profile-F` |

- $\theta$ is a parameter set including branch lengths, weights, and rates.
- If only `--opt-gtr` is set: Step 3 and 4 are skipped. The script only optimizes GTR matrices and global parameters.
- If only `--opt-profile-FO` or `--opt-profile-F` is set: Step 1 and 2 are skipped. The script optimizes only frequency profiles and global parameters.
- If `--opt-gtr` and either `--opt-profile-FO` or `--opt-profile-F` are set: All steps (1–4) are executed in each iteration.

**Profile optimization is experimental and may be unstable.** 

For optimizing GTR and profile parameters, soft-partitioning is used to approximate EM algorithm.
We generate a sub-alignment for each profile cluster or profile class. 
Each site is allocated round($p \times b$) times to the sub-alignment, where $p$ is a posterior probability for the class and $b$ is a scaling factor.


---

## 2. Dependencies & Installation
### 2.1. Download GTRspmix files
Please download the source code from the latest release in this repository.
Unzip the downloaded archive and navigate to the directory.

### 2.2. Software Requirements
GTRspmix script has been tested with following specific versions:
- Python v3.11.15
- [IQ-TREE](https://github.com/iqtree/iqtree3) v2.3.4/v3.0.1/v3.1.1 
- [gotree](https://github.com/evolbioinfo/gotree) v0.4.5 

### 2.3.a. Installation via Singularity (Recommended)
[Singularity](https://github.com/sylabs/singularity) is highly recommended for HPC clusters to ensure the reproducibility of the environment. The Singularity image includes both IQ-TREE and gotree.
```
sudo singularity build gtrspmix.sif singularity.def
singularity run gtrspmix.sif -h
```

### 2.3.b. Manual Installation
If you prefer not to use Singularity, you have to install IQ-TREE and gotree on your system.  
Then python requirements will be installed by 
```
pip install -r requirements.txt
```
If IQ-TREE and gotree are not available in your system `$PATH`, you must specify their absolute paths using the following flags during execution:
- `--iqtree /path/to/iqtree3`
- `--gotree /path/to/gotree`

---

## 3. Usage Guide

### 3.1. Preparation
In addition to alignment and guide tree, GTRspmix requires an initial profile mixture model.
- Custom Profiles: We recommend using [MaMMAL](https://github.com/TheBrownLab/mammal) or [MEOW](https://github.com/RogerLab/meow) to generate starting frequency profiles.

Or

- Empirical Models: Standard empirical models (C60 series and SXXCYY series) are pre-installed. You can specify these names (e.g., `--nexus-few C10 --nexus-many C60`, `--nexus C60`, and `--model S10pfamC60`) without providing external files.

### 3.2. Choose your running mode
Select a mode based on your starting input.

| Mode | Input Requirements | Use Case |
|:--:|:--:|:--|
| FromScratch<br> (SPPC) | `--nexus-few` & <br> `--nexus-many` | Cluster a large profile set (e.g. MEOW60) into fewer groups (e.g. 10). | 
| FromScratch<br> (K-means) | `--nexus` & <br> `-km` | Directly cluster profiles using K-means. | 
| ReStart | `--nexus` & <br> `--json` | Resume an interrupted run using a model and clustering JSON from previous run. |
| PreDefined | `--model` | Fine-tune an empirical GTRspmix model (e.g., S10pfamC60). |

### 3.3. Select Parameters to be Optimized
You can control which parameters are optimized using the following flags:

- `--opt-gtr`: Optimize GTRs.  
- `--opt-profile-FO`: Optimize frequency profiles by ML estimation. (Note: This function is **Experimental**)
- `--opt-profile-F`: Optimize frequency profiles by weighted observed frequency. (Note: This function is **Experimental**)
- `--opt-gtr` and either `--opt-profile-FO` or `--opt-profile-F`: Performs full optimization of GTRspmix model parameters.

---

## 4. Core Output Files
| File | Description |
|:--:|:--:|
| `model_best.nex` | The final optimized model. |
| `GTRspmix_maker.log` | The main execution log. Check this file to monitor the optimization progress, specifically the $\ln L$ values for each iteration. | 
| `d_cluster.json` | Cluster mapping information. This JSON file records which Profile classes belong to which GTR cluster. Essential for restarting runs or manually inspecting the model structure. | 
| `model_X.nex` | The model file generated at iteration $X$. Essential for restarting runs. | 


---

## 5. Command-Line Options
All available flags can also be displayed by running `gtrspmix.py -h`.

### 5.1. Input Data (Required)

| Flag | Default | Description |
| --- | --- | --- |
| `-s`, `--fasta` | *(Required)* | Input training multiple sequence alignment in FASTA format. |
| `-t`, `-te`, `--tree` | *(Required)* | Input tree file in Newick format (all three flags are aliases). |

### 5.2. General Flags

| Flag | Default | Description |
| --- | --- | --- |
| `--opt-gtr` | `False` | Enable GTR exchangeability matrix optimization (Steps 1 & 2). |
| `-o`, `--outdir` | `./GTRspmix_out_YYYYMMDD` | Output directory path for logs, cluster mappings, and optimized models. |
| `-iqtree`, `--iqtree` | `iqtree3` | Path to the IQ-TREE executable. |
| `-gotree`, `--gotree` | `gotree` | Path to the `gotree` executable. |
| `-nt`, `-T` | `1` | Number of CPU threads passed to IQ-TREE. |
| `-mem`, `--mem` | `90%` | Maximum RAM limit passed to IQ-TREE (e.g., `100G` or `90%`). |
| `-seed`, `--seed` | *(None)* | Random number seed passed to IQ-TREE for reproducibility. |
| `--keep-tmp` | `False` | Keep intermediate soft-partitioned sub-alignment files. **Warning**: these files can be extremely large depending on the scaling factor (`--scale-gtr` / `--scale-profile`). |
| `--overwrite` | `False` | Overwrite an existing output directory. |
| `-v`, `--version` | — | Show the script version and exit. |
| `-h`, `--help` | — | Show the help message and exit. |

### 5.3. Model Settings

| Flag | Default | Description |
| --- | --- | --- |
| `-m`, `--model` | *(None)* | Name of a pre-defined GTRspmix model to use as the starting model (e.g., `S10pfamC60`) in **PreDefined** mode. |
| `-m-gtr20`, `--m-gtr20` | `POISSON` | Initial exchangeability matrix applied to all clusters before optimization (e.g., `POISSON`, `ELM`, `LG`, `Q.pfam`). |
| `-m-rate`, `-mrate`, `--mrate`, `--m-rate` | `G4` | Rate heterogeneity across sites (RHAS) model passed to IQ-TREE. Gamma (e.g., `G4`) and FreeRate (e.g., `R4`) models are supported. |
| `-nf`, `--nexus-few` | *(None)* | NEXUS file (or built-in model name) with fewer profile classes (e.g., `MEOW10.nex`, `C10`) used for **SPPC** clustering. |
| `-nm`, `--nexus-many` | *(None)* | NEXUS file (or built-in model name) with more profile classes (e.g., `MEOW60.nex`, `C60`) to be clustered in **SPPC** mode. |
| `-km`, `--kmeans` | *(None)* | Number of clusters (exchangeability matrices) to create via **K-means++** clustering of frequency profiles (e.g., `10`). |
| `-n`, `--nexus` | *(None)* | NEXUS profile model file (or built-in name) used for **K-means++**, **ReStart**, or profile-only optimization. |
| `-j`, `--json` | *(None)* | Profile-to-cluster mapping JSON file (`d_cluster.json`) from a previous run, required for **ReStart** mode. |

### 5.4. Convergence & Soft-Partitioning Settings

| Flag | Default | Description |
| --- | --- | --- |
| `-me`, `--epsilon` | `10` | Convergence threshold for the overall EM loop: optimization terminates when the total log-likelihood ($\ln L$) improvement between iterations falls below this value. |
| `-me-theta`, `--epsilon-theta` | `0.01` | Log-likelihood epsilon passed to IQ-TREE during global parameter ($\theta$) optimization (Steps 1 & 3). |
| `-me-gtr`, `--epsilon-gtr` | `0.99` | Log-likelihood epsilon passed to IQ-TREE during GTR matrix optimization on each sub-alignment (Step 2). |
| `--scale-gtr` | `10` | Scaling factor $b$ for soft-partitioning during GTR optimization; each site is replicated $\mathrm{round}(p \times b)$ times per cluster. |
| `--forever` | `False` | Run iterations continuously until manually terminated (equivalent to setting `--epsilon 0.0`). |

### 5.5. Profile Optimization (Experimental)

| Flag | Default | Description |
| --- | --- | --- |
| `--opt-profile-FO` | `False` | Enable frequency profile optimization via ML estimation (`FO`) in IQ-TREE (Steps 3 & 4). |
| `--opt-profile-F` | `False` | Enable frequency profile optimization via weighted observed frequencies (`F`) (Steps 3 & 4). |
| `-me-pro`, `--epsilon-profile` | `0.01` | Log-likelihood epsilon passed to IQ-TREE during profile optimization (Step 4). |
| `--scale-profile` | `1000` | Scaling factor $b$ for soft-partitioning during profile optimization. |

---

## 6. Command Examples
Detailed flags can be found via `gtrspmix.py --help`. Below are typical command examples.

### Optimize 10 GTRs with MEOW60 profiles (SPPC clustering)
```bash
gtrspmix.py \
--opt-gtr \
-s alignment.fasta \
-te guide.treefile \
--nexus-few meow_10.nex \
--nexus-many meow_60.nex \
-m-gtr20 ELM \
-m-rate G4 \
--scale-gtr 10 \
-me-theta 0.01 \
-me-gtr 0.99 \
-me 10 \
-nt 8 \
-mem 100G \
-o GTRspmix_out
```

### Optimize 10 GTRs with MEOW60 profiles (K-means clustering)
```bash
gtrspmix.py \
--opt-gtr \
-s alignment.fasta \
-te guide.treefile \
--kmeans 10 \
--nexus meow_60.nex \
-m-gtr20 ELM \
-m-rate G4 \
--scale-gtr 10 \
-me-theta 0.01 \
-me-gtr 0.99 \
-me 10 \
-nt 8 \
-mem 100G \
-o GTRspmix_out
```

### Optimize 10 GTRs with MEOW60 profiles (Restarting)
When you restart runs, please copy latest nexus file and d_cluster.json file. Then specify new output directory.
```bash
gtrspmix.py \
--opt-gtr \
-s alignment.fasta \
-te guide.treefile \
--json d_cluster.json \
--nexus model_best.nex \
-m-rate G4 \
--scale-gtr 10 \
-me-theta 0.01 \
-me-gtr 0.99 \
-me 10 \
-nt 8 \
-mem 100G \
-o GTRspmix_out_restart
```

### Fine-tune S10pfamC60 model
```bash
gtrspmix.py \
--opt-gtr \
-s alignment.fasta \
-te guide.treefile \
--model S10pfamC60 \
-m-rate G4 \
--scale-gtr 10 \
-me-theta 0.01 \
-me-gtr 0.99 \
-me 10 \
-nt 8 \
-mem 100G \
-o GTRspmix_out
```

### Optimize 10 GTRs and 60 profiles (SPPC)
```bash
gtrspmix.py \
--opt-gtr \
--opt-profile-FO \
-s alignment.fasta \
-te guide.treefile \
--nexus-few meow_10.nex \
--nexus-many meow_60.nex \
-m-gtr20 ELM \
-m-rate G4 \
--scale-gtr 10 \
--scale-profile 100 \
-me-theta 0.01 \
-me-gtr 0.99 \
-me-pro 0.01 \
-me 10 \
-nt 8 \
-mem 100G \
-o GTRspmix_out
```

### Optimize only profiles
```bash
gtrspmix.py \
--opt-profile-FO \
-s alignment.fasta \
-te guide.treefile \
--nexus meow_60.nex \
-m-gtr20 ELM \
-m-rate G4 \
--scale-profile 100 \
-me-theta 0.01 \
-me-pro 0.01 \
-me 10 \
-nt 8 \
-mem 100G \
-o GTRspmix_out
```

---

## 7. Licence
This project is licensed under the GPL-3.0 License. See the `LICENSE` file for details.






