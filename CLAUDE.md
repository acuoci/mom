# CLAUDE.md

@AGENTS.md
@AI_CONTEXT.md
@CLAUDE.local.md

## Build & test
Out-of-source only, in `build/`. Never configure in the repo root.

```bash
# Core only (dictionary OFF)
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DEIGEN3_INCLUDE_DIR=$EIGEN3_DIR
# With typed-grammar dictionary support
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DEIGEN3_INCLUDE_DIR=$EIGEN3_DIR \
      -DMOM_USE_DICTIONARY=ON -DDICTIONARY_DIR=$DICTIONARY_DIR
cmake --build build -j
ctest --test-dir build --output-on-failure
ctest --test-dir build -R VerifyAllVariants --output-on-failure   # single test
```

- A change is done only when both configurations (dictionary OFF and ON) build with zero warnings and all ctest targets pass.
- Use a separate build dir (for example `build-nodict/`) for the second configuration instead of reconfiguring `build/`.
