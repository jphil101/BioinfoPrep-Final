# Publishing `njalign` to PyPI (first release, 0.1.0)

**Publish `njswalig` 0.3.0 first** (see `../njswalig/PUBLISHING.md`). njalign depends on it, so installing
njalign fails until njswalig 0.3.0 is on PyPI.

Run these on your Mac:

```bash
cd "/Users/jphil/Documents/#0 - Mini-Kamikaze/#0 - Bioinfo/BioinfoPrep-Final/njalign"
```

## 0. Before the first upload

1. **Check the name is still free.** Open https://pypi.org/project/njalign/. It should say "404 Not Found".
2. **Check the author line** in `pyproject.toml` (`authors = [{ name = "jphil101" }]`); it is shown publicly.
3. **Use an "Entire account" API token.** It's a new project, so a token scoped to `njswalig` or `fitchtree`
   won't work. Create one at pypi.org → Account settings → API tokens → *Add API token*, scope "Entire account".

## 1. Build

```bash
python3 -m pip install --upgrade build twine
rm -rf dist
python3 -m build              # dist/njalign-0.1.0.tar.gz and dist/njalign-0.1.0-py3-none-any.whl
python3 -m twine check dist/* # both should say PASSED
```

## 2. Upload

```bash
python3 -m twine upload dist/*
#   username: __token__
#   password: <your Entire-account PyPI token>
```

(Practising on TestPyPI first would need njswalig 0.3.0 on TestPyPI too, so it's simpler to skip it here.)

## 3. Check it

```bash
python3 -m pip install --upgrade njalign
python3 -c "import njalign, njswalig; print(njalign.__version__, njswalig.__version__)"   # 0.1.0 0.3.0
```

## Afterwards

- Swap the Entire-account token for one scoped to `njalign`.
- For a later fix: raise `__version__` in `src/njalign/__init__.py`, then repeat steps 1 and 2.
  PyPI never accepts the same version twice.
