# Makefile for Dirichlet Progression Finder.
#
# Builds the CPU executable (DirichletProgression) and/or the CUDA GPU
# executable (DirichletProgression-gpu), both from the same sources.
# The two executables are byte-identical in behaviour: --gpu/--cpu
# selects the backend at runtime, and the GPU build falls back to the
# CPU path on any GPU failure.
#
# Usage (from an MSYS2 UCRT64 shell on Windows, or a normal terminal
# on Linux/macOS -- `make` needs to find g++/nvcc in PATH):
#
#   make            build both (skips the GPU build if nvcc is missing)
#   make cpu        CPU build only:  g++ -O3 -march=native -std=c++17 -pthread
#   make gpu        GPU build only:  nvcc -O3 -arch=sm_120 -std=c++17 -DDP_WITH_CUDA
#   make check      build both, then verify CPU/GPU batches are byte-identical
#   make clean      remove both executables
#   make help       show this summary
#
# Overridable variables (command line wins over the defaults below):
#
#   make cpu CXXFLAGS="-O2 -std=c++17 -pthread"      # custom CPU flags
#   make gpu CUDA_ARCH=sm_90                          # other GPU architectures
#   make gpu DP_BLOCK=128 DP_TILE=4                   # kernel tuning (see gpu_search.cu)
#   make DEBUG=1                                      # -O0 -g instead of -O3
#   make gpu NVCC=/path/to/nvcc.exe                   # non-default CUDA install
#
# On Windows the GPU build needs an MSVC host compiler (cl.exe) in PATH;
# if it is not found, the gpu rule auto-locates the newest MSVC Build
# Tools / Windows Kits x64 install under "Program Files (x86)" and uses
# it for that invocation. Running from a VS Developer prompt also works.
# The CPU build needs MinGW-w64 g++ (MSYS2) or any C++17 compiler.

# ---------------------------------------------------------------------------
# Toolchain and flags
# ---------------------------------------------------------------------------

# Windows .exe suffix, empty elsewhere.
ifeq ($(OS),Windows_NT)
EXE_SUFFIX := .exe
endif

CXX ?= g++
NVCC ?= nvcc

CXXFLAGS ?= -O3 -march=native -std=c++17 -pthread

# Default GPU architecture: RTX 5080 (compute capability 12.0).
CUDA_ARCH ?= sm_120
NVCCFLAGS ?= -O3 -std=c++17 -DDP_WITH_CUDA -arch=$(CUDA_ARCH)

# Host-compiler flags for nvcc: MSVC on Windows, GCC/Clang elsewhere.
# (std::thread in the shared source needs -pthread on POSIX hosts.)
ifeq ($(OS),Windows_NT)
NVCC_HOST_FLAGS := -Xcompiler /EHsc -Xcompiler /MD
else
NVCC_HOST_FLAGS := -Xcompiler -pthread
endif

# Kernel tuning macros honoured by gpu_search.cu (defaults: 128 / 2).
ifneq ($(strip $(DP_BLOCK)),)
NVCCFLAGS += -DDP_BLOCK=$(DP_BLOCK)
endif
ifneq ($(strip $(DP_TILE)),)
NVCCFLAGS += -DDP_TILE=$(DP_TILE)
endif

# make DEBUG=1 --O0 -g for both builds.
ifeq ($(DEBUG),1)
CXXFLAGS := -O0 -g -std=c++17 -pthread
NVCCFLAGS := -O0 -g -std=c++17 -DDP_WITH_CUDA -arch=$(CUDA_ARCH)
endif

CPU_EXE := DirichletProgression$(EXE_SUFFIX)
GPU_EXE := DirichletProgression-gpu$(EXE_SUFFIX)

.DELETE_ON_ERROR:
.PHONY: all cpu gpu check test clean help

# ---------------------------------------------------------------------------
# Targets
# ---------------------------------------------------------------------------

# Both builds. The GPU build is skipped (with a message) when nvcc is
# not installed, so `make` still succeeds on CPU-only machines.
all:
	@$(MAKE) cpu
	@if command -v $(NVCC) >/dev/null 2>&1; then \
		$(MAKE) gpu; \
	else \
		echo "Skipping GPU build: $(NVCC) not found in PATH (run 'make gpu' after installing CUDA)."; \
	fi

cpu: $(CPU_EXE)

gpu: $(GPU_EXE)

$(CPU_EXE): DirichletProgression.cpp
	$(CXX) $(CXXFLAGS) -o $@ $<

# Single nvcc invocation compiling the shared source and the CUDA kernel,
# exactly as documented in the README. On Windows, if cl.exe is not in
# PATH, locate the newest MSVC + Windows Kits x64 installs and prepend
# them -- all in one shell invocation so the PATH change survives.
# MSYS2_ARG_CONV_EXCL="*" stops MSYS2 rewriting the /EHsc and /MD host
# flags into bogus C:/msys64/... paths when nvcc is run from an MSYS2
# shell (harmless on other platforms).
$(GPU_EXE): DirichletProgression.cpp gpu_search.cu gpu_search.h
	@if [ -n "$$WINDIR" ] && ! command -v cl >/dev/null 2>&1; then \
		msvc=$$(ls -d "/c/Program Files (x86)/Microsoft Visual Studio/"*/BuildTools/VC/Tools/MSVC/*/bin/Hostx64/x64 2>/dev/null | sort | tail -1); \
		sdk=$$(ls -d "/c/Program Files (x86)/Windows Kits/10/bin/"*/x64 2>/dev/null | sort | tail -1); \
		[ -n "$$msvc" ] && PATH="$$msvc:$$PATH"; \
		[ -n "$$sdk" ] && PATH="$$sdk:$$PATH"; \
		export PATH; \
		command -v cl >/dev/null 2>&1 || { echo "error: nvcc needs an MSVC host compiler (cl.exe) in PATH on Windows -- run from a VS Developer prompt or install Visual Studio Build Tools." >&2; exit 1; }; \
	fi; \
	command -v $(NVCC) >/dev/null 2>&1 || { echo "error: $(NVCC) not found in PATH -- install the CUDA Toolkit (or set NVCC=/path/to/nvcc)." >&2; exit 1; }; \
	MSYS2_ARG_CONV_EXCL="*" $(NVCC) $(NVCCFLAGS) $(NVCC_HOST_FLAGS) -o $@ DirichletProgression.cpp gpu_search.cu

# Build both, then check that a CPU batch and a GPU batch over s = 1..20000
# produce byte-identical CSV output, that --single agrees, and that the
# CPU-only build rejects --gpu. Uses throwaway files under mktemp -d, so
# exhaustive_results.csv and its .state file are never touched.
check: $(CPU_EXE) $(GPU_EXE)
	@tmp=$$(mktemp -d) || exit 1; \
	trap 'rm -rf "$$tmp"' EXIT; \
	test "$$(./$(CPU_EXE) --single 1)" = "1,2" || { echo "check: CPU --single 1 mismatch"; exit 1; }; \
	./$(CPU_EXE) --no-progress --start 1 --steps 20000 --output "$$tmp/cpu.csv" --state "$$tmp/cpu.state" >/dev/null || { echo "check: CPU batch failed"; exit 1; }; \
	./$(GPU_EXE) --no-progress --gpu --start 1 --steps 20000 --output "$$tmp/gpu.csv" --state "$$tmp/gpu.state" >/dev/null || { echo "check: GPU batch failed"; exit 1; }; \
	diff -q "$$tmp/cpu.csv" "$$tmp/gpu.csv" >/dev/null || { echo "check: CPU/GPU outputs differ"; exit 1; }; \
	if ./$(CPU_EXE) --gpu --start 1 --steps 1 --output "$$tmp/should-not-exist.csv" 2>/dev/null; then \
		echo "check: CPU-only build accepted --gpu"; exit 1; \
	fi; \
	echo "check: OK (CPU and GPU byte-identical on s = 1..20000)"

test: check

clean:
	rm -f $(CPU_EXE) $(GPU_EXE)

help:
	@echo "Dirichlet Progression Finder -- make targets:"
	@echo "  make            build CPU and GPU executables (GPU skipped if nvcc is missing)"
	@echo "  make cpu        build $(CPU_EXE)   ($(CXX) $(CXXFLAGS))"
	@echo "  make gpu        build $(GPU_EXE)   ($(NVCC) $(NVCCFLAGS) $(NVCC_HOST_FLAGS))"
	@echo "  make check      build both and verify CPU/GPU outputs are byte-identical"
	@echo "  make clean      remove both executables"
	@echo ""
	@echo "Overrides: CUDA_ARCH=sm_90  DP_BLOCK=128  DP_TILE=4  DEBUG=1  CXXFLAGS=...  NVCC=..."
