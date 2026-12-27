# Finite Element Method in Python

Python solutions to selected examples and problems from **Daryl L. Logan, *A First Course in the Finite Element Method*, 6th Edition** (Cengage Learning), built on a small finite element library written from scratch.

The element matrices, shape functions, B-matrices, Gauss quadrature and assembly are all coded by hand with NumPy, with no FE package underneath. The aim is to show the path from theory to working code.

> **Disclaimer:** This is an independent study project. It is not affiliated with or endorsed by the author or publisher. Problem statements are not reproduced here, and the code is my own work. Please use the book to follow along.

---

## What's in the repository

| Folder | Topic | Contents |
|---|---|---|
| [`ch03_truss/`](ch03_truss) | Bars and plane trusses | 1 example, 8 problems, incl. a tapered bar with a mesh convergence study ([README](ch03_truss/README.md)) |
| [`ch04_beams/`](ch04_beams) | Euler-Bernoulli beams | 11 examples, 11 problems: distributed and triangular loads, internal hinges, symmetry, bending moment diagrams |
| [`ch06_plane_stress_strain/`](ch06_plane_stress_strain) | Plane stress and strain, CST | 3 examples, 7 problems: element stiffness, stresses, principal stresses |
| [`ch10_isometric/`](ch10_isometric) | Isoparametric formulation | 4 examples, 2 problems, and 4 Jupyter notebooks (1D 2-, 3- and 4-node elements, Q4) |
| [`ch13_heat_transfer/`](ch13_heat_transfer) | 1D heat conduction and convection | 4 examples |

### The `fem/` library

```
fem/
├── elements/
│   ├── bar.py        # 1D bar and 2D truss element stiffness and assembly
│   ├── beam.py       # Euler-Bernoulli and Timoshenko beams, hinged ends,
│   │                 # consistent nodal loads, bending moment recovery
│   ├── cst.py        # Constant-strain triangle: area, B-matrix, principal stresses
│   ├── Q4.py         # 4-node isoparametric quadrilateral: shape functions, Jacobian, B-matrix
│   └── heat.py       # 1D heat conduction: nodal temperatures, heat flux
├── constitutiveMatrix.py   # Plane stress, plane strain, isotropic and orthotropic D matrices
├── gauss.py                # Gauss-Legendre points and weights on any interval
├── momentOfInertia.py      # Section properties
├── displacementResults.py  # Formatted result tables
└── plotting.py             # Beam, truss and CST result plots
```

## Results

| Tapered bar: error at the free end vs number of elements (ch. 3) | CST mesh, original and deformed (ch. 6) |
|:---:|:---:|
| ![Convergence](docs/img/tapered_bar_convergence.png) | ![CST](docs/img/cst_deformed_mesh.png) |

The tapered-bar error falls by about a factor of 4 each time the mesh is halved, which is the second-order convergence expected for linear bar elements with a midpoint area.

## How to run

**Requirements:** Python 3.10 or later, NumPy and Matplotlib (Jupyter and SymPy for the notebooks).

```bash
git clone https://github.com/PortelaRenan/FiniteElementCodes.git
cd FiniteElementCodes
pip install numpy matplotlib jupyter sympy
python "ch06_plane_stress_strain/Example 6.02.py"
```

Each script adds the repository root to the Python path, so it can be run from any folder. Results are printed to the console, and some scripts open plots.

## How results are checked

Each script prints the quantities the book asks for (displacements, reactions, stresses, temperatures), so they can be compared with the book's answers. The tapered bar in chapter 3 is also compared with its closed-form solution. There is no automated test suite yet.

## Roadmap

- Automated tests that compare each script's results with the book's answers, run by GitHub Actions
- Convergence studies for the beam and Q4 elements
- More chapters (frames, linear-strain triangle, axisymmetric elements, structural dynamics)

## Reference

Logan, D. L. *A First Course in the Finite Element Method*, 6th ed., Cengage Learning.

## License

Code is released under the MIT License (see [`LICENSE`](LICENSE)). Book content, figures and problem text remain the property of the publisher and are not reproduced here.

## Contact

**Renan Portela**, PhD in Mechanical Engineering (University of Waterloo, Canada) · Master's in Mechanical Engineering (UNICAMP)

[![LinkedIn](https://img.shields.io/badge/LinkedIn-0A66C2?logo=linkedin&logoColor=white)](https://www.linkedin.com/in/renan-miranda-portela/)

Feedback, corrections and suggestions are welcome through issues or pull requests.
