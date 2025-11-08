#!/bin/bash
################################################################################
# ExPfact Installation Script
# This script installs ExPfact with all dependencies, including a custom
# PyTorch installation for specific CUDA support.
################################################################################

set -e  # Exit on error

# Colors for output
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
NC='\033[0m' # No Color

# Get the absolute path of the script directory
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

echo -e "${BLUE}════════════════════════════════════════════════════════${NC}"
echo -e "${BLUE}   ExPfact Installation Script${NC}"
echo -e "${BLUE}════════════════════════════════════════════════════════${NC}"
echo ""

################################################################################
# Step 1: Check prerequisites and get Environment Name
################################################################################
echo -e "${YELLOW}[Step 1/6]${NC} Checking for prerequisites..."

# Check for conda
if ! command -v conda &> /dev/null; then
    echo -e "${RED}❌ conda is not installed or not in PATH${NC}"
    echo "Please install Miniconda or Anaconda and ensure it is initialized."
    exit 1
fi
echo -e "${GREEN}✓${NC} Found: $(conda --version)"

# Check for environment file
if [ ! -f "$SCRIPT_DIR/environment.yml" ]; then
    echo -e "${RED}❌ environment.yml not found in $SCRIPT_DIR${NC}"
    exit 1
fi
echo -e "${GREEN}✓${NC} 'environment.yml' found."

# Automatically get ENV_NAME from the YAML file
ENV_NAME=$(grep 'name:' "$SCRIPT_DIR/environment.yml" | awk '{print $2}')
if [ -z "$ENV_NAME" ]; then
    echo -e "${RED}❌ Could not determine environment name from 'environment.yml'. Make sure it has a 'name: your-env-name' line.${NC}"
    exit 1
fi
echo -e "${GREEN}✓${NC} Target environment name is '$ENV_NAME'."
echo ""


################################################################################
# Step 2: Create base conda environment
################################################################################
echo -e "${YELLOW}[Step 2/6]${NC} Creating base conda environment..."

# Check if environment already exists
if conda env list | grep -q "^\s*$ENV_NAME\s"; then
    echo -e "${YELLOW}⚠ Environment '$ENV_NAME' already exists. Skipping creation.${NC}"
else
    echo "Creating environment '$ENV_NAME' (this may take 5-10 minutes)..."
    conda env create -f "$SCRIPT_DIR/environment.yml"
    echo -e "${GREEN}✓${NC} Base environment created successfully"
fi
echo ""

################################################################################
# Step 3: Verify and Install PyTorch with CUDA
################################################################################
echo -e "${YELLOW}[Step 3/6]${NC} Verifying PyTorch installation..."

# Check if PyTorch is installed and CUDA is available.
if conda run -n "$ENV_NAME" python -c "import torch; exit(0) if torch.cuda.is_available() else exit(1)" &> /dev/null; then
    TORCH_INFO=$(conda run -n "$ENV_NAME" python -c "import torch; print(f'PyTorch {torch.__version__} (CUDA available: {torch.cuda.is_available()})')")
    echo -e "${GREEN}✓${NC} PyTorch with CUDA is already installed: $TORCH_INFO"
else
    echo -e "${YELLOW}⚠ PyTorch with CUDA not found or misconfigured. Installing now...${NC}"
    echo "This may take several minutes."
    
    # Install PyTorch with specific CUDA support using pip
    conda run -n "$ENV_NAME" pip3 install torch torchvision --index-url https://download.pytorch.org/whl/cu130
    
    # Verify the installation again
    if conda run -n "$ENV_NAME" python -c "import torch; exit(0) if torch.cuda.is_available() else exit(1)" &> /dev/null; then
        TORCH_INFO=$(conda run -n "$ENV_NAME" python -c "import torch; print(f'PyTorch {torch.__version__} (CUDA available: {torch.cuda.is_available()})')")
        echo -e "${GREEN}✓${NC} Successfully installed: $TORCH_INFO"
    else
        echo -e "${RED}❌ PyTorch installation failed or CUDA is not available after install.${NC}"
        echo "Please check your NVIDIA drivers and system's CUDA compatibility."
        exit 1
    fi
fi
echo ""


################################################################################
# Step 4: Compile Cython module
################################################################################
echo -e "${YELLOW}[Step 4/6]${NC} Compiling Cython module (calc_dpred)..."

# Change to the 'python' directory to run the setup script, then automatically return
(
    cd "$SCRIPT_DIR/python"
    conda run -n "$ENV_NAME" python setup_calc_dpred.py build_ext --inplace
)

# Check if compilation was successful
if ls "$SCRIPT_DIR/python/calc_dpred"*.so 1> /dev/null 2>&1; then
    echo -e "${GREEN}✓${NC} Cython module compiled successfully"
else
    echo -e "${RED}❌ Cython compilation failed${NC}"
    exit 1
fi
echo ""

################################################################################
# Step 5: Install R in conda environment
################################################################################
echo -e "${YELLOW}[Step 5/6]${NC} Installing R in conda environment..."

if conda run -n "$ENV_NAME" which R &> /dev/null; then
    echo -e "${GREEN}✓${NC} R is already installed in environment"
else
    echo "Installing R..."
    conda install -n "$ENV_NAME" -c conda-forge r-base -y
    echo -e "${GREEN}✓${NC} R installed successfully"
fi

R_VERSION=$(conda run -n "$ENV_NAME" R --version 2>/dev/null | head -n1)
echo -e "${GREEN}✓${NC} $R_VERSION"
echo ""

################################################################################
# Step 6: Create global launcher script
################################################################################
echo -e "${YELLOW}[Step 6/6]${NC} Creating global 'expfact-v2' command..."

INSTALL_DIR="$HOME/.local/bin"
mkdir -p "$INSTALL_DIR"

# --- EDITED PART: Changed the name of the launcher ---
LAUNCHER_NAME="expfact-v2"
LAUNCHER_PATH="$INSTALL_DIR/$LAUNCHER_NAME"

# Create the launcher script
cat > "$LAUNCHER_PATH" << EOF
#!/bin/bash
# ExPfact Global Launcher
# Auto-generated by install.sh

# Get conda base path
CONDA_BASE=\$(conda info --base 2>/dev/null)
if [ -z "\$CONDA_BASE" ]; then echo "❌ Error: Could not find conda installation"; exit 1; fi
source "\$CONDA_BASE/etc/profile.d/conda.sh"

# Activate environment
conda activate $ENV_NAME 2>/dev/null || { echo "❌ Failed to activate conda environment '$ENV_NAME'"; exit 1; }

# Set PYTHONPATH to include the backend scripts
export PYTHONPATH="$SCRIPT_DIR/python:\$PYTHONPATH"

# Launch GUI
cd "$SCRIPT_DIR/guiApp"
python main.py "\$@"

# Deactivate on exit (optional, runs after GUI closes)
conda deactivate
EOF

chmod +x "$LAUNCHER_PATH"
echo -e "${GREEN}✓${NC} Created launcher at: $LAUNCHER_PATH"

# Add launcher directory to PATH if not already present
if [[ ":$PATH:" != *":$HOME/.local/bin:"* ]]; then
    echo -e "${YELLOW}⚠ Adding $HOME/.local/bin to your PATH${NC}"
    # Detect shell config file
    SHELL_CONFIG_FILE=""
    if [ -n "$ZSH_VERSION" ]; then SHELL_CONFIG_FILE="$HOME/.zshrc"; elif [ -n "$BASH_VERSION" ]; then SHELL_CONFIG_FILE="$HOME/.bashrc"; else SHELL_CONFIG_FILE="$HOME/.profile"; fi
    
    echo '' >> "$SHELL_CONFIG_FILE"
    echo "# Added by ExPfact installer to make \"$LAUNCHER_NAME\" command available" >> "$SHELL_CONFIG_FILE"
    echo 'export PATH="$HOME/.local/bin:$PATH"' >> "$SHELL_CONFIG_FILE"
fi
echo ""

################################################################################
# Installation Complete
################################################################################
echo -e "${GREEN}════════════════════════════════════════════════════════${NC}"
echo -e "${GREEN}   Installation Complete! ✓${NC}"
echo -e "${GREEN}════════════════════════════════════════════════════════${NC}"
echo ""
# --- EDITED PART: Updated the final instructions ---
echo "You can now run ExPfact from anywhere using the command:"
echo -e "  ${BLUE}${LAUNCHER_NAME}${NC}"
echo ""

# --- FINAL INSTRUCTIONS ---
if (return 0 2>/dev/null); then
    # Script was sourced, so PATH is already updated in this shell
    echo -e "${GREEN}✓${NC} '$LAUNCHER_NAME' command is now available in this terminal."
else
    # Script was executed, user needs to update their shell
    echo -e "${YELLOW}⚠ FINAL STEP: To make the '$LAUNCHER_NAME' command available, you must now update your current terminal.${NC}"
    echo "Please run the following command:"
    
    if [ -n "$ZSH_VERSION" ]; then SHELL_CONFIG_FILE="$HOME/.zshrc"; elif [ -n "$BASH_VERSION" ]; then SHELL_CONFIG_FILE="$HOME/.bashrc"; else SHELL_CONFIG_FILE="$HOME/.profile"; fi
    echo -e "  ${BLUE}source $SHELL_CONFIG_FILE${NC}"
    echo ""
    echo "After running this, the '$LAUNCHER_NAME' command will work immediately."
fi

echo ""
echo "To manually activate the environment: conda activate $ENV_NAME"
echo "To uninstall: conda env remove -n $ENV_NAME && rm $LAUNCHER_PATH"
echo ""
