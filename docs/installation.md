# Installation

`transientdata` needs Python 3.11 or newer. Install it from GitHub:

```sh
git clone https://github.com/gmzsebastian/transientdata.git
cd transientdata
python -m pip install -e .
```

This also installs the dependencies: `numpy`, `scipy`, `astropy` and `dust_extinction`.
The plotting examples in these pages also need `matplotlib`, which is not a dependency.

Check the installation with:

```sh
python -c "import transientdata; print(transientdata.__version__)"
```

## ADS token (recommended)

With an ADS token, the package can look up a paper's title, DOI and arXiv number
directly. Create one in your
[ADS account settings](https://ui.adsabs.harvard.edu/user/settings/token) and set it in
your shell, for example in `~/.zshrc` or `~/.bashrc`:

```sh
export ADS_TOKEN="your-token"
```

`ADS_DEV_KEY` works too, and is used first if both are set. The token is only sent to the
ADS API and is not written to any output.

Without a token, the package looks up the DOI in SIMBAD and then the arXiv number in
Semantic Scholar. This works for many papers, but not all.
