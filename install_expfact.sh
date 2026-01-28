#!/bin/bash
################################################################################
# ExPfact Installation Script
# This script installs ExPfact with all dependencies, including a custom
# PyTorch installation for specific CUDA support.
################################################################################



set -e

# Colors for output
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
NC='\033[0m'

ENV_NAME="exPfact-v2"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

echo -e "${BLUE}════════════════════════════════════════════════════════${NC}"
echo -e "${BLUE}   ExPfact Installation Script (CUDA 13+ Ready)${NC}"
echo -e "${BLUE}════════════════════════════════════════════════════════${NC}"

# 1. Prerequisites Check
echo -e "${YELLOW}[1/5]${NC} Checking for Conda..."
if ! command -v conda &> /dev/null; then
    echo -e "${RED}❌ conda not found. Please install Miniconda/Anaconda first.${NC}"
    exit 1
fi

# 2. Creating environment
echo -e "${YELLOW}[2/5]${NC} Setting up Conda environment (Python 3.11 + R 4.3)..."
if conda env list | grep -q "^\s*$ENV_NAME\s"; then
    echo "Removing existing environment..."
    conda env remove -n "$ENV_NAME" -y
fi
conda env create -f "$SCRIPT_DIR/environment.yml" -y

# 3. Detecting GPU and installing PyTorch
echo -e "${YELLOW}[3/5]${NC} Detecting CUDA and installing PyTorch..."
if command -v nvidia-smi &> /dev/null; then
    # Extract version (e.g., 12.2)
    RAW_VER=$(nvidia-smi | grep -oP 'CUDA Version: \K[0-9]+\.[0-9]+' | head -n1)
    # Convert to integer for easier comparison (12.2 -> 122)
    CUDA_INT=$(echo $RAW_VER | sed 's/\.//')

    echo -e "${GREEN}✓${NC} Detected Driver CUDA Support: $RAW_VER"

    if [ "$CUDA_INT" -ge 130 ]; then
        INDEX="cu130"
    elif [ "$CUDA_INT" -ge 124 ]; then
        INDEX="cu124"
    elif [ "$CUDA_INT" -ge 121 ]; then
        INDEX="cu121"
    elif [ "$CUDA_INT" -ge 118 ]; then
        INDEX="cu118"
    else
        INDEX="cpu"
        echo -e "${YELLOW}⚠ Driver version is too low for modern GPU PyTorch.${NC}"
    fi

    echo "Installing PyTorch build: $INDEX"
    conda run -n "$ENV_NAME" pip install torch torchvision --index-url https://download.pytorch.org/whl/$INDEX
else
    echo -e "${YELLOW}⚠ No GPU detected. Installing CPU version.${NC}"
    conda run -n "$ENV_NAME" pip install torch torchvision --index-url https://download.pytorch.org/whl/cpu
fi

# 4. Compiling Cython
echo -e "${YELLOW}[4/5]${NC} Compiling backend modules..."
(
    cd "$SCRIPT_DIR/python"
    conda run -n "$ENV_NAME" python setup_calc_dpred.py build_ext --inplace
)

# 5. Launcher and Path Setup
echo -e "${YELLOW}[5/5]${NC} Creating global command shortcut..."
BIN_DIR="$HOME/.local/bin"
mkdir -p "$BIN_DIR"
LAUNCHER_PATH="$BIN_DIR/expfact-v2"

cat > "$LAUNCHER_PATH" << EOF
#!/bin/bash
# Auto-generated ExPfact Launcher
CONDA_BASE=\$(conda info --base)
source "\$CONDA_BASE/etc/profile.d/conda.sh"
conda activate $ENV_NAME
export PYTHONPATH="$SCRIPT_DIR/python:\$PYTHONPATH"
cd "$SCRIPT_DIR/guiApp"
python main.py "\$@"
EOF
chmod +x "$LAUNCHER_PATH"

# Detect Shell Config
SHELL_CONFIG="$HOME/.bashrc"
[[ "$SHELL" == *"zsh"* ]] && SHELL_CONFIG="$HOME/.zshrc"

# Add to Path permanently if not already there
if [[ ":$PATH:" != *":$BIN_DIR:"* ]]; then
    echo -e "\n# ExPfact Path" >> "$SHELL_CONFIG"
    echo "export PATH=\"\$HOME/.local/bin:\$PATH\"" >> "$SHELL_CONFIG"
    echo -e "${GREEN}✓${NC} Added $BIN_DIR to $SHELL_CONFIG"
fi

echo -e "\n${GREEN}════════════════════════════════════════════════════════${NC}"
echo -e "${GREEN}   Installation Complete! ✓${NC}"
echo -e "${GREEN}════════════════════════════════════════════════════════${NC}"

echo -e "To start, reopen your terminal or run: ${BLUE}source $(basename $SHELL_CONFIG)${NC}"
echo -e "Then type: ${BLUE}expfact-v2${NC}"
