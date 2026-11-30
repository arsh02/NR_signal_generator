# Open-source RTL compile & simulation flow for the NR TX OFDM accelerator.
# Modelled on the MIPS repository flow; supports nvc (default) and GHDL.
#
# Usage (from the tr_accelerator directory):  make -C scripts <target> [VAR=value]
#   make -C scripts setup          check prerequisites
#   make -C scripts vectors        regenerate golden vectors (python3 + numpy)
#   make -C scripts compile        analyse all sources
#   make -C scripts sim            full-chain system test (tb_tr_accel)
#   make -C scripts test           all testbenches: tb_qam tb_cp tb_ifft tb_tr_accel
#   make -C scripts sim TOP=tb_ifft   run a single testbench
#   make -C scripts sim WAVES=1    also dump a waveform
#   make -C scripts clean
#
# Variables:
#   SIM        nvc | ghdl                  (default: nvc)
#   TOP        testbench entity for 'sim'  (default: tb_tr_accel)
#   STD        93 | 08                     (default: 93)
#   STOP_TIME  simulation guard length     (default: 50ms; TBs stop themselves)
#   WAVES      1 to dump waveforms         (default: 0)
#
# Outputs: comp/<SIM>/ (libraries, logs), run/<SIM>/ (run dir, waveform, logs).
# The testbenches read vectors from sim/vectors/ via ../../sim/vectors/.

SHELL       := /bin/bash
.SHELLFLAGS := -o pipefail -c

SIM       ?= nvc
TOP       ?= tb_tr_accel
STD       ?= 93
STOP_TIME ?= 50ms
WAVES     ?= 0
TBS       := tb_qam tb_cp tb_ifft tb_tr_accel

SCRIPTS   := $(abspath $(dir $(lastword $(MAKEFILE_LIST))))
ROOT      := $(abspath $(SCRIPTS)/..)
FILELIST  := $(SCRIPTS)/sources.f

COMP_OUT  := $(ROOT)/comp/$(SIM)
COMP_LOGS := $(COMP_OUT)/logs
WORK      := $(COMP_OUT)/work
RUN_OUT   := $(ROOT)/run/$(SIM)

SOURCES   := $(addprefix $(ROOT)/,$(shell sed -e 's/\#.*//' $(FILELIST)))
IS_2008   := $(filter 08 2008,$(STD))

ifeq ($(SIM),nvc)
  NVC       := nvc --std=$(if $(IS_2008),2008,1993) --work=work:$(WORK)
  ANALYSE   = $(NVC) -a --relaxed $(SOURCES)
  ELAB      = $(NVC) -e $(1)
  RUN       = $(NVC) -r $(1) --stop-time=$(STOP_TIME) \
              $(if $(filter 1,$(WAVES)),--wave=$(RUN_OUT)/$(1).fst)
  MKWORK    :=
else ifeq ($(SIM),ghdl)
  GHDL_FLAGS := --std=$(if $(IS_2008),08,93c) -fsynopsys --workdir=$(WORK)
  ANALYSE   = ghdl -a $(GHDL_FLAGS) $(SOURCES)
  ELAB      = ghdl -e $(GHDL_FLAGS) $(1)
  RUN       = ghdl -r $(GHDL_FLAGS) $(1) --stop-time=$(STOP_TIME) \
              $(if $(filter 1,$(WAVES)),--wave=$(RUN_OUT)/$(1).ghw)
  MKWORK    := $(WORK)
else
  $(error SIM must be 'nvc' or 'ghdl', got '$(SIM)')
endif

ANALYSED := $(COMP_OUT)/.analysed

.PHONY: help setup vectors compile sim test clean

help:
	@sed -n '1,/^$$/p' $(lastword $(MAKEFILE_LIST)) | sed 's/^# \{0,1\}//'

setup:
	@$(SCRIPTS)/setup_tools.sh --sim $(SIM)

vectors:
	python3 $(ROOT)/model/gen_vectors.py --outdir $(ROOT)/sim/vectors

compile: $(ANALYSED)

$(ANALYSED): $(SOURCES) $(FILELIST)
	@command -v $(SIM) >/dev/null 2>&1 || { echo "$(SIM) not found: run 'make -C scripts setup'"; exit 1; }
	@mkdir -p $(MKWORK) $(COMP_LOGS)
	@echo "[$(SIM)] analysing $(words $(SOURCES)) files (VHDL-$(STD)) -> $(COMP_LOGS)/compile.log"
	@cd $(COMP_OUT) && $(ANALYSE) 2>&1 | tee $(COMP_LOGS)/compile.log
	@touch $@

sim: $(ANALYSED)
	@mkdir -p $(RUN_OUT)/logs
	@echo "[$(SIM)] $(TOP) -> $(RUN_OUT)/logs/$(TOP).log"
	@cd $(RUN_OUT) && $(call ELAB,$(TOP)) 2>&1 | tee logs/$(TOP).log
	@cd $(RUN_OUT) && $(call RUN,$(TOP)) 2>&1 | tee -a logs/$(TOP).log

test: $(ANALYSED)
	@set -e; for tb in $(TBS); do $(MAKE) --no-print-directory -f $(lastword $(MAKEFILE_LIST)) sim TOP=$$tb; done
	@echo "ALL TESTBENCHES PASSED"

clean:
	rm -rf $(ROOT)/comp $(ROOT)/run
