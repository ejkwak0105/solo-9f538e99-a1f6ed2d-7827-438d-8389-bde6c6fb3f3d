# Makefile for the thermal-strip periodic-pulse batch solver.
#
# Targets:
#   make all          build static+shared library, CLI/service, examples, tests
#   make lib          build build/libthermal_batch.a and build/libthermal_batch.so
#   make app          build build/thermal-batch (CLI + HTTP service)
#   make static-app   build a statically linked build/thermal-batch-static
#   make test         build and run the unit/self test binary
#   make selftest     run the shipped `thermal-batch selftest` checks
#   make bench        run the 32-group CPU benchmark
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
PIC_OBJ  := $(BUILD)/thermal_batch_pic.o
LIB_A    := $(BUILD)/libthermal_batch.a
LIB_SO   := $(BUILD)/libthermal_batch.so
APP      := $(BUILD)/thermal-batch
APP_ST   := $(BUILD)/thermal-batch-static
TEST_BIN := $(BUILD)/test_solver
EX_CPP   := $(BUILD)/bench_link_example
EX_C     := $(BUILD)/c_link_example

HEADERS  := include/thermal_batch/thermal_batch.hpp \
            include/thermal_batch/thermal_batch_c.h \
            src/minjson.hpp

.PHONY: all lib app static-app test selftest bench run clean

all: lib app $(TEST_BIN) $(EX_CPP) $(EX_C)

$(BUILD):
	mkdir -p $(BUILD)

$(CORE_OBJ): src/thermal_batch.cpp $(HEADERS) | $(BUILD)
	$(CXX) $(CXXFLAGS) -c src/thermal_batch.cpp -o $@

$(PIC_OBJ): src/thermal_batch.cpp $(HEADERS) | $(BUILD)
	$(CXX) $(CXXFLAGS) -fPIC -c src/thermal_batch.cpp -o $@

$(LIB_A): $(CORE_OBJ)
	ar rcs $@ $(CORE_OBJ)

$(LIB_SO): $(PIC_OBJ)
	$(CXX) -shared -Wl,-soname,libthermal_batch.so.1 -o $@ $(PIC_OBJ) $(LDLIBS)

lib: $(LIB_A) $(LIB_SO)

$(APP): src/app.cpp $(CORE_OBJ) $(HEADERS) | $(BUILD)
	$(CXX) $(CXXFLAGS) src/app.cpp $(CORE_OBJ) -o $@ $(LDLIBS)

$(APP_ST): src/app.cpp src/thermal_batch.cpp $(HEADERS) | $(BUILD)
	$(CXX) $(CXXFLAGS) -static -O2 src/app.cpp src/thermal_batch.cpp -o $@ $(LDLIBS)

app: $(APP)

static-app: $(APP_ST)

$(TEST_BIN): test/test_solver.cpp $(LIB_A) $(HEADERS) | $(BUILD)
	$(CXX) $(CXXFLAGS) test/test_solver.cpp $(LIB_A) -o $@ $(LDLIBS)

$(EX_CPP): examples/link_example.cpp $(LIB_A) $(HEADERS) | $(BUILD)
	$(CXX) $(CXXFLAGS) examples/link_example.cpp $(LIB_A) -o $@ $(LDLIBS)

$(EX_C): examples/c_link_example.c $(LIB_A) include/thermal_batch/thermal_batch_c.h | $(BUILD)
	$(CC) $(CFLAGS) examples/c_link_example.c $(LIB_A) -o $@ -lstdc++ -lm $(LDLIBS)

test: $(TEST_BIN)
	$(TEST_BIN)

selftest: $(APP)
	$(APP) selftest

bench: $(APP)
	$(APP) bench 32

run: $(APP)
	$(APP) serve --host 0.0.0.0 --port 8080

clean:
	rm -rf $(BUILD)
