#!/bin/bash
#
#   bash Install_HInt.sh [--accept-model-terms=alphafold3]

set -e
set -o pipefail


# === CONFIG ===
ENV_NAME="HInt"
CONDA_BIN="${CONDA_BIN:-conda}"
ENV_PATH="$($CONDA_BIN info --base)/envs/$ENV_NAME"

echo "=== Initializing conda ==="
if [[ "$CONDA_BIN" == *micromamba* ]] || [[ "$CONDA_BIN" == *mamba* ]]; then
    eval "$($CONDA_BIN shell hook --shell=bash)"
else
    source "$($CONDA_BIN info --base)/etc/profile.d/conda.sh"
fi


if $CONDA_BIN env list | awk '{print $1}' | grep -qx "$ENV_NAME"; then
    echo "=== Removing existing conda environment ==="
    $CONDA_BIN remove -n "$ENV_NAME" --all -y

elif [ -d "$ENV_PATH" ]; then
    echo "=== Removing leftover environment directory ==="
    rm -rf "$ENV_PATH"

fi

echo "=== Creating environment ==="
$CONDA_BIN create -n $ENV_NAME -y \
    -c conda-forge -c bioconda -c nvidia/label/cuda-13.0.2 \
    python=3.12 \
    pdbfixer=1.10 \
    mafft \
    kalign2 \
    hhsuite \
    hmmer \
    mmseqs2=18.8cc5c \
    git \
    libstdcxx-ng=13 \
    setuptools=81 \
    cuda-toolkit=13.0


echo "=== Installing HInt ==="

$CONDA_BIN run -n $ENV_NAME pip install -U hint-ppi

$CONDA_BIN run -n $ENV_NAME pip install -v "alphapulldown @ git+https://github.com/Qrouger/AlphaPulldown.git"

$CONDA_BIN run -n $ENV_NAME pip install  --no-deps \
"colabfold[alphafold-minus-jax] @ git+https://github.com/sokrypton/ColabFold"


echo "=== Installing AlphaFold3 ==="
if [ -d "alphafold3" ]; then
    rm -rf alphafold3
fi

$CONDA_BIN run -n $ENV_NAME git clone https://github.com/KosinskiLab/alphafold3

cd alphafold3

$CONDA_BIN run -n $ENV_NAME git checkout 98785987139da9781ba271b159c93efaaf23a06f

$CONDA_BIN run -n $ENV_NAME pip install . --no-deps

$CONDA_BIN run -n $ENV_NAME build_data || echo "WARNING: build_data failed"

cd ..

echo "=== DeepLocPro ==="
if [ ! -d "deeplocpro" ]; then
   $CONDA_BIN run -n $ENV_NAME git clone https://github.com/Jaimomar99/deeplocpro
fi
cd deeplocpro

$CONDA_BIN run -n $ENV_NAME pip install -q . torch==2.6.0
$CONDA_BIN run -n $ENV_NAME pip install -q triton==3.1.0
$CONDA_BIN run -n $ENV_NAME pip install -q nvidia-cudnn-cu12==9.26.0.51


cd ..

# Last: the AlphaFold 3 weights refuse without DeepMind's terms, which must not leave
# the rest of HInt half-installed.
echo "=== cf-af3 and cf-af2 ==="
if [ ! -d "colabfold-cuda" ]; then
   # --recursive: cpp/ is a submodule, and build.sh refuses it empty.
   $CONDA_BIN run -n $ENV_NAME git clone --recursive https://github.com/sokrypton/colabfold-cuda
fi

$CONDA_BIN run -n $ENV_NAME bash colabfold-cuda/build.sh af3 af2

$CONDA_BIN run -n $ENV_NAME bash -c 'cp --remove-destination colabfold-cuda/cf-af3 colabfold-cuda/cf-af2 "$CONDA_PREFIX/bin/"

# The two checkpoints AlphaPulldown asks cf-af2 for, one per family. AlphaFold 3's
# weights are fetched after them, since only that download can refuse.
colabfold-cuda/cpp/featurise/fetch-weights model_1_ptm model_1_multimer_v3

colabfold-cuda/cpp/featurise/fetch-weights "$@" af3

echo "=== Installation completed successfully ==="

