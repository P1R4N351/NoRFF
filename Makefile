CC     ?= cc
CFLAGS := -std=c11 -O2 -Wall -Wextra -Werror -Wconversion -Wno-sign-conversion -Iinclude
ASAN_FLAGS := -fsanitize=address,undefined -fno-omit-frame-pointer -g
LIB    := -lm
SRCS   := src/novsa_dsp.c src/novsa_sync.c src/norff_lte.c src/norff_wifi.c src/norff_olla.c src/softsim_gate.c
OBJS   := $(patsubst src/%.c,build/%.o,$(SRCS))

.PHONY: all p10 bss test asan clean

all: build/norff_verify build/norff_olla_verify

build/%.o: src/%.c include/novsa.h include/norff.h include/softsim_gate.h src/norff_json.h
	@mkdir -p build
	$(CC) $(CFLAGS) -c $< -o $@

build/norff_verify: $(OBJS) tools/norff_verify.c include/novsa.h include/norff.h src/norff_json.h
	@mkdir -p build
	$(CC) $(CFLAGS) $(OBJS) tools/norff_verify.c -o build/norff_verify $(LIB)

build/norff_verify_asan: $(SRCS) tools/norff_verify.c include/novsa.h include/norff.h src/norff_json.h
	@mkdir -p build
	$(CC) $(CFLAGS) $(ASAN_FLAGS) $(SRCS) tools/norff_verify.c -o build/norff_verify_asan $(LIB)

build/norff_olla_verify: $(OBJS) tools/norff_olla_verify.c include/norff.h src/norff_json.h
	@mkdir -p build
	$(CC) $(CFLAGS) $(OBJS) tools/norff_olla_verify.c -o build/norff_olla_verify $(LIB)

build/norff_olla_verify_asan: $(SRCS) tools/norff_olla_verify.c include/norff.h src/norff_json.h
	@mkdir -p build
	$(CC) $(CFLAGS) $(ASAN_FLAGS) $(SRCS) tools/norff_olla_verify.c -o build/norff_olla_verify_asan $(LIB)

build/json_contract: $(OBJS) tests/json_contract.c
	$(CC) $(CFLAGS) $(OBJS) tests/json_contract.c -o $@ $(LIB)

build/json_contract_asan: $(SRCS) tests/json_contract.c include/norff.h src/norff_json.h
	@mkdir -p build
	$(CC) $(CFLAGS) $(ASAN_FLAGS) $(SRCS) tests/json_contract.c -o $@ $(LIB)

build/test_tx_variant: src/softsim_gate.c tests/test_tx_variant.c include/softsim_gate.h
	@mkdir -p build
	$(CC) $(CFLAGS) src/softsim_gate.c tests/test_tx_variant.c -o $@ $(LIB)

build/test_tx_variant_asan: src/softsim_gate.c tests/test_tx_variant.c include/softsim_gate.h
	@mkdir -p build
	$(CC) $(CFLAGS) $(ASAN_FLAGS) src/softsim_gate.c tests/test_tx_variant.c -o $@ $(LIB)

p10:
	@python3 -c 'import glob,re,sys; bad=0; wh=0; ml=0; files=sorted(glob.glob("src/*.c")); \
	[None for f in files for lines in [open(f).read().splitlines()] for st in [[k for k,l in enumerate(lines) if l=="{"]] for en in [[k for k,l in enumerate(lines) if l=="}"]] for s in st for e in [next((x for x in en if x>s), s)] if (e-s+1>60 and (print(f"P10_LONG_FN {f}:{s+1}: {e-s+1} lines") or True))]; \
	bad=sum(1 for f in files for lines in [open(f).read().splitlines()] for st in [[k for k,l in enumerate(lines) if l=="{"]] for en in [[k for k,l in enumerate(lines) if l=="}"]] for s in st for e in [next((x for x in en if x>s), s)] if e-s+1>60); \
	wh=sum(len(re.findall(r"\bwhile\s*\(", open(f).read())) for f in files); \
	ml=sum(len(re.findall(r"\b(malloc|calloc|realloc|free)\s*\(", open(f).read())) for f in files); \
	print(f"P10_FN_LEN_CHECK bad={bad} while={wh} alloc={ml}"); sys.exit(1 if (bad or wh or ml) else 0)'

bss: $(OBJS)
	@size $(OBJS)

test: build/norff_verify build/norff_olla_verify build/json_contract build/test_tx_variant p10 bss
	python3 tests/independent_rf_imperfection_ref.py ./build/norff_verify
	python3 tests/independent_olla_ref.py ./build/norff_olla_verify
	./build/json_contract
	./build/test_tx_variant

asan: build/norff_verify_asan build/norff_olla_verify_asan build/json_contract_asan build/test_tx_variant_asan
	python3 tests/independent_rf_imperfection_ref.py ./build/norff_verify_asan
	python3 tests/independent_olla_ref.py ./build/norff_olla_verify_asan
	./build/json_contract_asan
	./build/test_tx_variant_asan

clean:
	rm -rf build
