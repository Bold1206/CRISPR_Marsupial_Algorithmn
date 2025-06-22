# CRISPR_Marsupial_Algorithmhn

Design and score Marsupial-specific gRNAs with built-in off-target analysis via BWA and an interactive Streamlit UI.

## 🚀 Features
- Finds NGG/CCN PAMs on both strands  
- Off-target scanning (≤4 mismatches) using BWA MEM  
- Seed-region & GC% penalties, heatmap visualization  
- CLI and web UI (Streamlit) modes  

## 📦 Installation

```bash
git clone git@github.com:Bold1206/CRISPR_Marsupial_Algorithmhn.git
cd CRISPR_Marsupial_Algorithmhn
python3 -m venv venv
source venv/bin/activate
pip install -r requirements.txt
# (On macOS)
brew install bwa