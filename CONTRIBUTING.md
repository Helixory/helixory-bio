# Contributing to Helixory Bio

Welcome! A first contribution can be as small as correcting a description or
adding a test using a short synthetic nucleotide sequence.

Please follow the [Helixory contribution guidelines][community] and
[code of conduct][conduct]. Check existing issues before opening a new one.
If you want to change a public API, a scientific assumption or an output
format, discuss the change before writing code.

## 1. Prepare a local checkout

Fork this repository on GitHub, then clone your fork (replace YOUR-USERNAME).
New to forks and remotes? See the [Helixory Academy Git remotes & collaboration lesson](https://helixory.vercel.app/#courses/git/remotes-collaboration).

```bash
git clone https://github.com/YOUR-USERNAME/helixory-bio.git
cd helixory-bio
git switch -c improve-example
python -m venv .venv
```

Activate the virtual environment using the appropriate command for your shell.
See the [beginner tutorial](docs/first-steps.md#2-activate-the-environment)
for Linux, macOS and Windows commands.

```bash
python -m pip install -e .
```

## 2. Test before changing anything

```bash
python -m unittest discover -s tests -v
```

## 3. Make one focused change

- Library functions live in `src/helixory_bio/`.
- Tests live in `tests/`. Use small, deterministic examples with known
  expected outputs.
- The beginner walkthrough is in `docs/first-steps.md`; update it if a
  command, output or scientific assumption changes.
- Use synthetic or properly licensed input, never private biological or
  personal data. Document ambiguity handling and the GC denominator when
  relevant.

Run the tests again before committing. Open a pull request with a short
description, what you tested, and any remaining limitations.

The project license is [MIT](LICENSE). Contributions are subject to that
license and the shared community guidelines.

[community]: https://github.com/Helixory/.github/blob/main/CONTRIBUTING.md
[conduct]: https://github.com/Helixory/.github/blob/main/CODE_OF_CONDUCT.md
