#!/bin/bash
################################################################################
# ExPfact Installation Script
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
echo -e "${BLUE}   ExPfact Installation Script${NC}"
echo -e "${BLUE}════════════════════════════════════════════════════════${NC}"

# 1. Prerequisites Check
echo -e "${YELLOW}[1/4]${NC} Checking for Conda..."
if ! command -v conda &> /dev/null; then
    echo -e "${RED}❌ conda not found. Please install Miniconda/Anaconda first.${NC}"
    exit 1
fi

# 2. Creating environment
echo -e "${YELLOW}[2/4]${NC} Setting up Conda environment (Python 3.13 + R 4.3)..."
if conda env list | grep -q "^\s*$ENV_NAME\s"; then
    echo "Removing existing environment..."
    conda env remove -n "$ENV_NAME" -y
fi
conda env create -f "$SCRIPT_DIR/environment.yml" -y

# 3. Compiling Cython
echo -e "${YELLOW}[3/4]${NC} Compiling backend modules..."
(
    cd "$SCRIPT_DIR/python"
    conda run -n "$ENV_NAME" python setup_calc_dpred.py build_ext --inplace
)

# 4. Launcher and Path Setup
echo -e "${YELLOW}[4/4]${NC} Creating global command shortcut..."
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
