# Roots of Unity

**Newton's method on $z^n - 1$ as a left shift.**

Apply Newton's method to $z^n - 1$ and colour every starting point by the root it converges to. The connected coloured regions of the resulting fractal, its *leaves*, can be given **addresses** so that one Newton step simply deletes the first symbol of the address.

![Every leaf of the Newton fractal of z^3 - 1 labelled with its address](figures/fig1_addresses_n3.png)

## Read the paper

**[paper.md](paper.md)** is an informal paper with the statements, the proofs, five figures and the numerical checks. It renders directly on GitHub.

## The result in five lines

* Number the roots $k = 0, \dots, n-1$ (root $k = e^{2\pi i k/n}$) and call the sector between root $s$ and root $s+1$ **wedge $s$**.
* The **address** of a leaf is the list of wedges it passes through under iteration, followed by the root it ends on: $s_0 s_1 \dots s_{d-1}\cdot k$.
* Newton's map sends the leaf $s_0 s_1 \dots s_{d-1}\cdot k$ onto the leaf $s_1 \dots s_{d-1}\cdot k$.
* Different leaves have different addresses, and a word is an address exactly when $k$ is not one of the two roots that bound the last wedge.
* In the picture, an address is a walk from the origin through the tree of junctions (the points where leaves meet), followed by a colour; inside a leaf the itinerary continues as the binary digits of an angle.

## Notebooks

The notebooks are stored with their output, so they can be read on GitHub without running anything.

| Notebook | What it does |
|----------|--------------|
| [01 · Addresses and the shift](notebooks/01_addresses_and_the_shift.ipynb) | Wedges, itineraries, the address of a leaf, the shift, which words occur, pictures for $n = 3, 4, 5$. |
| [02 · Junctions, lenses and veins](notebooks/02_junctions_lenses_and_veins.ipynb) | What an address means in the picture: the junction tree, the ring of leaves around a junction, internal angles in binary. |
| [03 · Numerical checks](notebooks/03_numerical_checks.ipynb) | The six numerical tests behind the statements of the paper. |

## Run it

```
pip install -r requirements.txt

python newton_leaves.py address 3 0.31 0.52   # address of the leaf through 0.31 + 0.52i, and its orbit
python newton_leaves.py verify                # all numerical checks (about three minutes)
python make_figures.py                        # regenerate the figures of the paper (about ten minutes)
jupyter notebook notebooks/
```

In Python:

```python
import newton_leaves as nl

nl.address(-0.584 - 0.131j, n=3)      # (1, 2, 0, 2): the leaf 120·2
nl.shift((1, 2, 0, 2))                # (2, 0, 2):    its image under one Newton step
nl.centre((1, 2, 0, 2), 3)            # the point of that leaf that lands exactly on root 2
nl.plot_leaves(5)                     # the fractal for n = 5 with every visible leaf labelled
```

## Files

| File | |
|------|---|
| [`paper.md`](paper.md) | the paper |
| [`newton_leaves.py`](newton_leaves.py) | the module: map, inverse branches, addresses, junctions, internal angles, drawing, checks |
| [`make_figures.py`](make_figures.py) | regenerates `figures/` |
| [`notebooks/`](notebooks) | the three notebooks |
| [`figures/`](figures) | the figures of the paper |

## Credits

The shift property was found experimentally by Rafael Espericueta. The address system, proofs, checks, figures and code in this repository were produced with Claude (Anthropic); see the last section of the paper.

## License

Released under the [MIT License](LICENSE): free to use, copy, modify and redistribute, as long as the copyright notice is kept.
