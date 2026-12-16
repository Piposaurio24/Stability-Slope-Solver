# Contributing

Thanks for taking a look. This is a personal portfolio project, but issues and pull requests are welcome, especially reports of a case where the solver disagrees with a published result.

## Setting up

```bash
git clone https://github.com/Piposaurio24/Stability-Slope-Solver.git
cd Stability-Slope-Solver
python -m venv .venv
.venv\Scripts\activate          # macOS/Linux: source .venv/bin/activate
pip install -e ".[dev]"
```

## Before opening a pull request

```bash
ruff format .
ruff check .
pytest
```

GitHub Actions runs the same checks on every push and pull request.

## Conventions

- US units throughout: ft, pcf, psf, degrees. Say the unit in a comment wherever a number appears.
- Every equation the code uses is written out in [docs/theory.md](docs/theory.md). Change both together.
- A new feature comes with a test. A fix for a wrong factor of safety comes with a test that would have caught it.
- Input files are checked when they load: a mistake should fail with a message naming the key and the problem, never be silently ignored.
