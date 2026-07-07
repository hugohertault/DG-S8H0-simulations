# Makefile for DG-S8H0-simulations
# Builds standalone tests and provides install instructions for CLASS.

CC      ?= gcc
CFLAGS  = -O3 -Wall -Wextra -fPIC
LDFLAGS = -lm

DG_SRC  = dg_module/dark_geometry.c dg_module/dg_boltzmann.c dg_module/dg_klein_gordon.c
DG_HDR  = dg_module/dark_geometry.h dg_module/dg_boltzmann.h dg_module/dg_klein_gordon.h

.PHONY: all standalone kg_test python figures predictions library install patch help clean

# Default: build all standalone tests
all: standalone kg_test
	@echo ""
	@echo "Standalone tests built successfully."
	@echo "Run:"
	@echo "  ./test_dg   to verify all 10 algebraic identities"
	@echo "  ./test_kg   to verify Klein-Gordon evolution"
	@echo ""
	@echo "Next steps:"
	@echo "  make python      to run Python predictions and figures"
	@echo "  make install     to copy DG module into your CLASS"
	@echo "  make patch       to apply CLASS patches"
	@echo ""

# ============================================================================
# C standalone tests (no CLASS required)
# ============================================================================

standalone: test_dg

test_dg: $(DG_SRC) tests/test_dg_standalone.c
	@echo "Building DG identity test..."
	$(CC) $(CFLAGS) -DDG_STANDALONE -I dg_module -I tests \
	    dg_module/dark_geometry.c dg_module/dg_boltzmann.c \
	    tests/test_dg_standalone.c -o test_dg $(LDFLAGS)
	@echo "OK. Run ./test_dg to verify all 10 algebraic identities."

kg_test: test_kg

test_kg: $(DG_SRC) tests/test_kg_standalone.c
	@echo "Building Klein-Gordon test..."
	$(CC) $(CFLAGS) -DDG_STANDALONE -I dg_module -I tests \
	    dg_module/dark_geometry.c dg_module/dg_klein_gordon.c \
	    tests/test_kg_standalone.c -o test_kg $(LDFLAGS)
	@echo "OK. Run ./test_kg to verify Klein-Gordon evolution."

# ============================================================================
# Python predictions and figures
# ============================================================================

python: predictions figures

predictions:
	@echo "Running paper predictions (paper Section 4-5)..."
	cd python && python3 dg_predictions.py
	@echo ""
	@echo "OK. All identities verified."

figures:
	@echo "Generating paper figures..."
	cd python && python3 dg_figures.py
	@echo ""
	@echo "OK. Figures saved in figures/."

# ============================================================================
# CLASS integration
# ============================================================================

install:
	@if [ -z "$$CLASS_ROOT" ]; then \
	    echo "ERROR: set CLASS_ROOT to your CLASS root directory."; \
	    echo "Example: CLASS_ROOT=/path/to/class_public make install"; \
	    exit 1; \
	fi
	@echo "Installing DG module into $$CLASS_ROOT/dg_module/..."
	mkdir -p $$CLASS_ROOT/dg_module
	cp -v dg_module/* $$CLASS_ROOT/dg_module/
	@echo ""
	@echo "Module copied. Now apply the patches:"
	@echo "  cd \$$CLASS_ROOT"
	@echo "  patch -p1 < /path/to/this/repo/applied_patches/01_background_h.diff"
	@echo "  patch -p1 < /path/to/this/repo/applied_patches/02_background_c.diff"
	@echo "  patch -p1 < /path/to/this/repo/applied_patches/03_input_c.diff"
	@echo "  patch -p1 < /path/to/this/repo/applied_patches/05_Makefile.diff"
	@echo "  make clean && make class"

patch:
	@echo "Manual patch instructions:"
	@echo ""
	@echo "These patches MUST be applied to a CLASS source tree. Apply in order:"
	@echo ""
	@echo "  applied_patches/01_background_h.diff   - Add use_dg/dg_handle to struct background"
	@echo "  applied_patches/02_background_c.diff   - Init/free + thermo H(z) profile"
	@echo "  applied_patches/03_input_c.diff        - Parse 'use_dg = yes/no'"
	@echo "  applied_patches/05_Makefile.diff       - Add dg_module to build"
	@echo ""
	@echo "Optional (currently a no-op for safety, see comment in file):"
	@echo "  applied_patches/04_perturbations_c.diff"
	@echo ""
	@echo "Apply via: cd \$$CLASS_ROOT && patch -p1 < /path/to/repo/applied_patches/XX.diff"
	@echo ""
	@echo "Annotated explanations in patches/ (these are .c files with comments)."

# ============================================================================
# Cleanup
# ============================================================================

clean:
	rm -f test_dg test_kg dg_module/*.o
	rm -f kg_trajectory.dat

# ============================================================================
# Help
# ============================================================================

help:
	@echo ""
	@echo "DG-S8H0-simulations Makefile"
	@echo "============================"
	@echo ""
	@echo "Targets:"
	@echo "  make all          Build standalone tests (default)"
	@echo "  make standalone   Build C identity verification test"
	@echo "  make kg_test      Build Klein-Gordon evolution test"
	@echo "  make python       Run Python predictions and generate figures"
	@echo "  make install      Copy DG module into CLASS_ROOT"
	@echo "  make patch        Show CLASS patch instructions"
	@echo "  make clean        Remove build artifacts"
	@echo "  make help         Show this message"
	@echo ""
	@echo "Verification workflow:"
	@echo "  1. make all && ./test_dg && ./test_kg"
	@echo "  2. cd python && python3 dg_predictions.py"
	@echo "  3. CLASS_ROOT=/path/to/class make install && make patch"
	@echo ""
