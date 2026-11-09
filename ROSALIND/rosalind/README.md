# rosalind

[![PyPI version](https://shields.io)](https://pypi.org)
[![License: MIT](https://shields.io)](https://opensource.org)

Provides solutions to rosalind problems as python functions for standard rosalind problem file input formats.

## Features

## Installation

Install the package via `pip` from [PyPI](https://pypi.org/):

```bash
pip install rosalind
```

*Alternatively, if using `uv`:*
```bash
uv add rosalind
```

## Usage & Examples

```python
from rosalind import transcribe

rna_sequences = [transcribe(dna_sequence) for dna_sequence in dna_sequences]
```

## Configuration

## License

Distributed under the MIT License. See `LICENSE` for more information.
