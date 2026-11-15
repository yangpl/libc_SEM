CC = mpicc
CFLAGS ?= -O2 -g -Wall
TAPENADE_HOME ?= $(abspath $(dir $(shell command -v tapenade))/..)
TAPENADE ?= $(TAPENADE_HOME)/bin/tapenade
ADKIT = $(TAPENADE_HOME)/ADFirstAidKit
CPPFLAGS += -I../include -I. -I$(ADKIT)
LDLIBS += -lfftw3 -lm -lpthread
SHARED = cstd opt acq_init_close sim_init_close mesh_init_proj langrange_gll \
  mass_matrix_init setup_rho_cij examine_dt_dx computing_box timestepping \
  apply_abc extract_wavefield read_write_data setup_data_weight log_exp_scaling
LOCAL = main do_fwi do_modeling fg_fwi engine sem_objective
AD_NAMES = sem_objective_b sem_step_b sem_material_b
OBJ = $(addprefix build/,$(addsuffix .o,$(SHARED) $(LOCAL) $(AD_NAMES) sem_step sem_material adStack adBinomial))
PRIMAL_INPUT = ../src/timestepping.c ../src/apply_abc.c ../src/setup_rho_cij.c ../src/mass_matrix_init.c
GEN_OUTPUT = generated/.stamp generated/sem_objective_b.c generated/sem_step_b.c \
  generated/sem_material_b.c generated/sem_primal_b.h generated/sem_primal.h \
  generated/sem_objective_ad.h generated/sem_step.c generated/sem_material.c

.PHONY: all adjoint check clean
all: sem2d
sem2d: $(OBJ)
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ $^ $(LDLIBS)
adjoint: $(GEN_OUTPUT)
$(GEN_OUTPUT) &: sem_objective.c shot.h prepare_primal.py repair_generated.py generate_ad.sh $(PRIMAL_INPUT) ../include/sem2d.h
	sh generate_ad.sh $(TAPENADE)
	touch generated/.stamp
build/%.o: %.c generated/sem_primal.h generated/sem_objective_ad.h
	mkdir -p build
	$(CC) $(CPPFLAGS) $(CFLAGS) -MMD -MP -c $< -o $@
build/%.o: ../src/%.c
	mkdir -p build
	$(CC) $(CPPFLAGS) $(CFLAGS) -MMD -MP -c $< -o $@
build/%.o: generated/%.c generated/sem_primal_b.h
	mkdir -p build
	$(CC) $(CPPFLAGS) $(CFLAGS) -MMD -MP -c $< -o $@
build/adStack.c: $(ADKIT)/adStack.c prepare_runtime.py
	python3 prepare_runtime.py $< $@
build/adStack.o: build/adStack.c
	$(CC) $(CPPFLAGS) $(CFLAGS) -c $< -o $@
build/%.o: $(ADKIT)/%.c
	mkdir -p build
	$(CC) $(CPPFLAGS) $(CFLAGS) -c $< -o $@
check: sem2d
	TAPENADE_HOME=$(TAPENADE_HOME) TAPENADE=$(TAPENADE) python3 tests/run_tests.py
clean:
	rm -rf build generated tests/build __pycache__ tests/__pycache__
	rm -f sem2d
-include $(OBJ:.o=.d)
