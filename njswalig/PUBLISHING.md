# Publishing `njswalig` to PyPI

**Releasing 0.3.1 (adds `njswalig.njalign("aln.fasta", 80, 1000)` as a shortcut for `njbuild`; PyPI has
0.3.0):** the version in `src/njswalig/__init__.py` is already `0.3.1`. Run steps 1 and 3 below (TestPyPI is
optional). `njalign` itself needs no new release.

Run these on your Mac from the `njswalig` folder of this repo:

```bash
cd "/Users/jphil/Documents/#0 - Mini-Kamikaze/#0 - Bioinfo/BioinfoPrep-Final/njswalig"
```

## 0. Before the first upload

1. **Check the name is still free.** Open https://pypi.org/project/njswalig/. It should say "404 Not Found".
2. **Check the author line** in `pyproject.toml` (`authors = [{ name = "jphil101" }]`). Everything in that
   file is shown publicly on PyPI. To add an email: `authors = [{ name = "Your Name", email = "you@example.com" }]`.
3. **Create two accounts** if you don't already have them from publishing `fitchtree` (they are separate sites):
   - https://test.pypi.org/account/register/ (a practice site)
   - https://pypi.org/account/register/ (the real one)

   Verify your email on both and turn on two-factor authentication. Uploads need 2FA.
4. **Create an API token on each site.** Go to Account settings → API tokens → *Add API token*, with scope
   "Entire account". Project-only scope isn't possible until the project exists, so a token scoped to
   `fitchtree` won't work for this new project. Copy the token, which starts
   with `pypi-`. It's shown only once.

## 1. Build

```bash
python3 -m pip install --upgrade build twine
rm -rf dist
python3 -m build              # creates dist/njswalig-0.1.0.tar.gz and dist/njswalig-0.1.0-py3-none-any.whl
python3 -m twine check dist/* # both should say PASSED
```

## 2. Practice upload to TestPyPI

```bash
python3 -m twine upload --repository testpypi dist/*
#   username: __token__
#   password: <your TestPyPI token>
```

Check that it installs and works:

```bash
python3 -m pip install --index-url https://test.pypi.org/simple/ --extra-index-url https://pypi.org/simple/ njswalig
python3 -c "from njswalig import njalign; njalign.sequences(['ATCG', 'TTTA'], [2, -1, -2]).show()"
#   expected:
#   Needleman-Wunsch (global): Seq1 vs Seq2, score = -1
#   Seq1  ATCG
#         .|..
#   Seq2  TTTA
python3 -m pip uninstall -y njswalig
```

## 3. Real upload to PyPI

```bash
python3 -m twine upload dist/*
#   username: __token__
#   password: <your PyPI token>
```

The package is live at https://pypi.org/project/njswalig/ and `pip install njswalig` works for everyone.

## 4. Afterwards

- **Swap the token:** on pypi.org, delete the "Entire account" token and create one scoped to `njswalig` only.
- **To publish a fix later:** raise `__version__` in `src/njswalig/__init__.py` (e.g. `0.1.1`), then repeat
  steps 1 and 3. PyPI never accepts the same version number twice, even after you delete a release.

## Publishing an update (e.g. 0.1.0 -> 0.2.0)

```bash
cd "/Users/jphil/Documents/#0 - Mini-Kamikaze/#0 - Bioinfo/CodePrep"
git pull
cd njswalig
python3 -m pip install -e ".[test]" && python3 -m pytest -q     # everything should pass
```

If pip says *"editable mode currently requires a setuptools-based build"*, your pip is too old (macOS's
built-in Python ships pip 21). Upgrade it once with `python3 -m pip install --user --upgrade pip`, then
run the line again.

1. In `src/njswalig/__init__.py`, change `__version__ = "0.1.0"` to the new number. New features
   bump the middle number (`0.2.0`); a pure bug fix bumps the last (`0.1.1`).
2. Repeat steps 1 and 3 above (`rm -rf dist`, `python3 -m build`, `python3 -m twine check dist/*`,
   `python3 -m twine upload dist/*`). Step 2 (TestPyPI) is optional for an update.
3. Check https://pypi.org/project/njswalig/ shows the new version, then upgrade where you use it:
   `python3 -m pip install --upgrade njswalig`.

## Optional: skip typing the token every time

Create `~/.pypirc`:

```ini
[pypi]
username = __token__
password = pypi-...your project-scoped token...
```

Then run `chmod 600 ~/.pypirc` so other users on the Mac can't read it.
