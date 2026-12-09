# Makefile for the thermal-strip periodic-pulse batch solver and the
# thermal-expansion correction API.
#
# Targets:
#   make all          build static+shared library, CLI/service, examples, tests
#   make lib          build build/libthermal_batch.a and build/libthermal_batch.so
#   make app          build build/thermal-batch (CLI + HTTP service)
#   make static-app   build a statically linked build/thermal-batch-static
#   make test         build and run all unit/self test binaries
#   make selftest     run the shipped `thermal-batch selftest` checks
#   make bench        run the 32-group CPU benchmark
#   make verify-corr  end-to-end thermal-correction canonical check
#   make run          start the HTTP service on :8080
#   make clean        remove build/

CXX      ?= g++
CC       := gcc
CXXFLAGS ?= -std=c++17 -O2 -Wall -Wextra -Wpedantic -Iinclude -Isrc
CFLAGS   ?= -std=c11 -O2 -Wall -Wextra -Iinclude
LDFLAGS  ?=
LDLIBS   ?= -lpthread

BUILD    := build
CORE_OBJ := $(BUILD)/thermal_batch.o
CORR_OBJ := $(BUILD)/thermal_correction.o
PIC_OBJ  := $(BUILD)/thermal_batch_pic.o
CORR_PIC_OBJ := $(BUILD)/thermal_correction_pic.o
LIB_A    := $(BUILD)/libthermal_batch.a
LIB_SO   := $(BUILD)/libthermal_batch.so
APP      := $(BUILD)/thermal-batch
APP_ST   := $(BUILD)/thermal-batch-static
TEST_BIN := $(BUILD)/test_solver
CORR_TEST_BIN := $(BUILD)/test_correction
EX_CPP   := $(BUILD)/bench_link_example
EX_C     := $(BUILD)/c_link_example
EX_CORR_CPP := $(BUILD)/correction_example
EX_CORR_C := $(BUILD)/correction_c_link

HEADERS  := include/thermal_batch/thermal_batch.hpp \
            include/thermal_batch/thermal_batch_c.h \
            include/thermal_batch/thermal_correction.hpp \
            include/thermal_batch/thermal_correction_c.h \
            src/minjson.hpp

LIB_OBJS := $(CORE_OBJ) $(CORR_OBJ)
PIC_OBJS := $(PIC_OBJ) $(CORR_PIC_OBJ)

.PHONY: all lib app static-app test selftest bench verify-corr run clean

all: lib app $(TEST_BIN) $(CORR_TEST_BIN) $(EX_CPP) $(EX_C) $(EX_CORR_CPP) $(EX_CORR_C)

$(BUILD):
	mkdir -p $(BUILD)

$(CORE_OBJ): src/thermal_batch.cpp $(HEADERS) | $(BUILD)
	$(CXX) $(CXXFLAGS) -c src/thermal_batch.cpp -o $@

$(CORR_OBJ): src/thermal_correction.cpp $(HEADERS) | $(BUILD)
	$(CXX) $(CXXFLAGS) -c src/thermal_correction.cpp -o $@

$(PIC_OBJ): src/thermal_batch.cpp $(HEADERS) | $(BUILD)
	$(CXX) $(CXXFLAGS) -fPIC -c src/thermal_batch.cpp -o $@

$(CORR_PIC_OBJ): src/thermal_correction.cpp $(HEADERS) | $(BUILD)
	$(CXX) $(CXXFLAGS) -fPIC -c src/thermal_correction.cpp -o $@

$(LIB_A): $(LIB_OBJS)
	ar rcs $@ $(LIB_OBJS)

$(LIB_SO): $(PIC_OBJS)
	$(CXX) -shared -Wl,-soname,libthermal_batch.so.1 -o $@ $(PIC_OBJS) $(LDLIBS)

lib: $(LIB_A) $(LIB_SO)

$(APP): src/app.cpp $(LIB_OBJS) $(HEADERS) | $(BUILD)
	$(CXX) $(CXXFLAGS) src/app.cpp $(LIB_OBJS) -o $@ $(LDLIBS)

$(APP_ST): src/app.cpp src/thermal_batch.cpp src/thermal_correction.cpp $(HEADERS) | $(BUILD)
	$(CXX) $(CXXFLAGS) -static -O2 src/app.cpp src/thermal_batch.cpp src/thermal_correction.cpp -o $@ $(LDLIBS)

app: $(APP)

static-app: $(APP_ST)

$(TEST_BIN): test/test_solver.cpp $(LIB_A) $(HEADERS) | $(BUILD)
	$(CXX) $(CXXFLAGS) test/test_solver.cpp $(LIB_A) -o $@ $(LDLIBS)

$(CORR_TEST_BIN): test/test_correction.cpp $(LIB_A) $(HEADERS) | $(BUILD)
	$(CXX) $(CXXFLAGS) test/test_correction.cpp $(LIB_A) -o $@ $(LDLIBS)

$(EX_CPP): examples/link_example.cpp $(LIB_A) $(HEADERS) | $(BUILD)
	$(CXX) $(CXXFLAGS) examples/link_example.cpp $(LIB_A) -o $@ $(LDLIBS)

$(EX_C): examples/c_link_example.c $(LIB_A) include/thermal_batch/thermal_batch_c.h | $(BUILD)
	$(CC) $(CFLAGS) examples/c_link_example.c $(LIB_A) -o $@ -lstdc++ -lm $(LDLIBS)

$(EX_CORR_CPP): examples/correction_example.cpp $(LIB_A) $(HEADERS) | $(BUILD)
	$(CXX) $(CXXFLAGS) examples/correction_example.cpp $(LIB_A) -o $@ $(LDLIBS)

$(EX_CORR_C): examples/correction_c_link.c $(LIB_A) \
              include/thermal_batch/thermal_correction_c.h \
              include/thermal_batch/thermal_batch_c.h | $(BUILD)
	$(CC) $(CFLAGS) examples/correction_c_link.c $(LIB_A) -o $@ -lstdc++ -lm $(LDLIBS)

test: $(TEST_BIN) $(CORR_TEST_BIN)
	$(TEST_BIN)
	$(CORR_TEST_BIN)

selftest: $(APP)
	$(APP) selftest

bench: $(APP)
	$(APP) bench 32

verify-corr: $(APP) $(CORR_TEST_BIN)
	bash scripts/verify_correction.sh

run: $(APP)
	$(APP) serve --host 0.0.0.0 --port 8080

clean:
	rm -rf $(BUILD)
