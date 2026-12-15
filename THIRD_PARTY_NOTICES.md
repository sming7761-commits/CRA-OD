# Provenance and third-party notices

## Historical comparator

The [CRA-FI snapshot](https://github.com/sming7761-commits/CRA-FI/tree/64693a668ad139c0c6f56eb40b467e4e61fb81f5) is a separate work by Yiming Sun and Chunyan Wang. Its [copyright notice](https://github.com/sming7761-commits/CRA-FI/blob/64693a668ad139c0c6f56eb40b467e4e61fb81f5/COPYRIGHT) reserves rights. Follow those terms before replay. The two comparator modules are obtained separately. The MIT notice for the external project's nature_style.py applies only to that module, which is neither bundled nor imported here.

CRA-OD provides its own adapter in baseline.py and the paired study outputs in results/cra.csv. The local generator in protocol.py implements the same four noise laws and sampling order as CRA-FI experiment.py. The original rank-atom approach is documented in [EP-PRM](https://github.com/sming7761-commits/EPPRM-complete-rank-atoms). No EP-PRM checkout is needed.

## Installed libraries

No Python dependency distributions are bundled. Consult their installed license files for the complete terms and component notices.

- NumPy and SciPy use BSD-style licenses with additional component notices.
- Matplotlib uses its own PSF-based license. The figures use DejaVu Sans from Matplotlib, subject to the DejaVu and Bitstream Vera font notices.
- Pillow, used by the plotting stack, carries the MIT-CMU license.
- Optional baseline replay uses Numba and llvmlite (BSD-style terms). See also llvmlite's third-party notices for LLVM components.

The CRA-OD copyright notice does not supersede these terms.
