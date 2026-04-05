CC = gcc
CFLAGS = -Wall -O0 -g
DBG = lldb

.PHONY: build-main
build-main: build-dir
	$(CC) $(CFLAGS) -o build/main src/main.c -lm -lSDL3

.PHONY: check
check:
	@which $(CC) > /dev/null && echo "SUCCESS: $(CC) is installed" || echo "ERROR: $(CC) not found, please install clang"

.PHONY: build-dir
build-dir:
	mkdir -p build

.PHONY: build-test
build-test: build-dir
	$(CC) $(CFLAGS) -o build/test src/test.c

.PHONY: run
run: build-main
	./build/main

# .PHONY: test
# test: build-test
# 	./build/test

# .PHONY: debug
# debug: build-main
# 	$(DBG) ./build/main

clean:
	rm -rf ./build
