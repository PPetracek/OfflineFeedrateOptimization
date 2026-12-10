# Third-party notices

This index accompanies the MATLAB feedrate-optimization experiments. The paths in the tables are relative to `Toolboxes/`. Keep the original notices in the source files and package directories when redistributing them. The license texts in `LICENSES/` supplement those originals.

## Project-authored software

The [BSD 3-Clause License](LICENSE) (SPDX identifier `BSD-3-Clause`) covers the original MATLAB code in this repository, including the project-authored arclength routines, and the authors’ own native bridge code distributed in `Toolboxes/OpenNURBSWrapper/OpenNURBSWrapper.mexw64`. The MATLAB experiment and figure-generation scripts are part of the project-authored software.

The bundled openNURBS library and other third-party code within the MEX binary retain the terms listed below. Oliver Woodford’s `mex_interface.m` and `str2fun.m` retain his license. Individual third-party routines and project modifications to third-party files remain subject to their applicable upstream terms. Redistribution of a combined work containing GPL-covered routines must also comply with the applicable GPL. The project grant applies to software. Licensing of datasets, exported figures and manuscript material is outside its scope.

## Packages used by the paper experiments

| Component and location | Use in the experiments | License or notice |
|---|---|---|
| D. M. Spink, NURBS Toolbox — `NurbsToolbox/` | Construct and evaluate NURBS curves and insert knots. This distribution also contains individually licensed routines listed below. | [Bundled BSD 2-Clause notice](LICENSES/Spink-NURBS.txt) |
| Octave NURBS routines — `NurbsToolbox/` | Spline-basis derivatives and knot removal when joining segments. | [GPL version 2](LICENSES/GPL-2.0.txt) and [GPL version 3](LICENSES/GPL-3.0.txt). The source headers permit later versions as recorded below. |
| John D’Errico, Symbolic Polynomial Manipulation — `SymbolicPolynomials/` | `gaussquadrule` and its polynomial routines supply quadrature for the optimization objective. | [Bundled BSD 2-Clause notice](LICENSES/DErrico-Symbolic-Polynomials.txt) |
| Greg von Winckel, Legendre–Gauss Quadrature Weights and Nodes — `ArclengthApproximation/Chebyshev/Toolboxes/lgwt/` | `lgwt` supplies quadrature nodes and weights used to calculate toolpath arclength. | [Bundled BSD 2-Clause notice](LICENSES/Von-Winckel-lgwt.txt) |
| Oliver Woodford, MATLAB class wrapper for a C++ class — `MatlabToCScripts/mex_interface.m` and `str2fun.m` | Access the compiled C++ curve object from MATLAB. Both helper files match upstream v1.4.1 after normalizing line endings. | [Upstream BSD 2-Clause notice](LICENSES/Woodford-MEX-interface.txt) |
| Robert McNeel & Associates, openNURBS — used by `OpenNURBSWrapper/` | Native curve evaluation and derivatives. | [Version-matched upstream README, including its legal section](LICENSES/openNURBS/McNeel-readme.txt) and [McNeel’s 6.x branch notice](LICENSES/openNURBS/McNeel-6.x-LICENSE.txt). Native component notices follow. |

### Individual NURBS file notices

The file-specific grants below are stated in the distributed MATLAB source. The original headers identify each file’s authors and retain the “or any later version” grant. The package-level Spink notice and these individual notices should travel together.

| MATLAB file | License stated in file |
|---|---|
| `NurbsToolbox/crvkntremove.m` | GPL-3.0-or-later |
| `NurbsToolbox/nurbs_toolbox/basisfunder.m` | GPL-2.0-or-later |
| `NurbsToolbox/nurbs_toolbox/curvederivcpts.m` | GPL-2.0-or-later |
| `NurbsToolbox/nurbs_toolbox/curvederiveval.m` | GPL-2.0-or-later |
| `NurbsToolbox/nurbs_toolbox/nrbcrvderiveval.m` | GPL-2.0-or-later |
| `NurbsToolbox/nurbs_toolbox/nrbderiv2.m` | GPL-2.0-or-later |
| `NurbsToolbox/nurbs_toolbox/nrbderiv3.m` | GPL-2.0-or-later |
| `NurbsToolbox/nurbs_toolbox/nrbdeval2.m` | GPL-2.0-or-later |

### Native component notices

The supplied Windows MEX contains the openNURBS version string `6.1.18014.22401`. The public version header at the source revision linked below contains the same identifier. The MEX also contains the zlib 1.2.3 version banners and FreeType symbols. The matching openNURBS source includes FreeType 2.6.3. The version match identifies the source of the accompanying notices. The original build manifest was unavailable.

| Component | Accompanying notices |
|---|---|
| zlib 1.2.3, Jean-loup Gailly and Mark Adler | [License header from the matching zlib source](LICENSES/openNURBS/zlib-1.2.3.txt). McNeel’s README also quotes an older zlib notice. |
| FreeType 2.6.3 | [Upstream license options](LICENSES/openNURBS/FreeType/LICENSE.TXT), [FreeType Project License](LICENSES/openNURBS/FreeType/FTL.TXT), and [upstream GPLv2 text](LICENSES/openNURBS/FreeType/GPLv2.TXT). Portions of this software are copyright © 2016 The FreeType Project (www.freetype.org). All rights reserved. |
| FreeType source-module notices supplied with the matching tree | [BDF driver](LICENSES/openNURBS/FreeType/bdf-notice.txt), [PCF driver](LICENSES/openNURBS/FreeType/pcf-notice.txt), [hash routines](LICENSES/openNURBS/FreeType/fthash-notice.txt), and [embedded gzip/zlib](LICENSES/openNURBS/FreeType/gzip-zlib.txt). |
| openNURBS MD5 implementation | Derived from the RSA Data Security, Inc. MD5 Message-Digest Algorithm. The supplied static archive includes the openNURBS MD5 object. [RSA MD5 notice](LICENSES/openNURBS/RSA-MD5-notice.txt) |

## Auxiliary packages present in the supplied tree

These packages have existing license files and are outside the execution path of the three paper experiments. Keep their notices if their directories are included in the release.

| Component | Location | License |
|---|---|---|
| Tamas Kis, Newton’s Method | `ArclengthApproximation/Chebyshev/NewtonRhapson/` | [Bundled MIT license](LICENSES/auxiliary/Kis-Newtons-Method.txt) |
| Lateef Adewale Kareem, Fast_chebyshevT | `ArclengthApproximation/Chebyshev/Toolboxes/Fast_chebyshevT/` | [Bundled BSD 3-Clause notice](LICENSES/auxiliary/Kareem-Fast-chebyshevT.txt) |

## Sources for recovered texts

- The Spink, D’Errico, von Winckel, Kis and Kareem notices are byte-for-byte copies of the license files distributed with this code. The GPL designations come from the individual MATLAB source headers. [Octave NURBS 1.4.4](https://gnu-octave.github.io/packages/nurbs/) · [GNU GPL v2 text](https://www.gnu.org/licenses/old-licenses/gpl-2.0.txt) · [GNU GPL v3 text](https://www.gnu.org/licenses/gpl-3.0.txt)
- Oliver Woodford’s license is from the release containing the two matching helper files. [Upstream license](https://github.com/ojwoodford/mex_class_wrapper/blob/e1cf77802f556b59ae940006650db7359bff5556/license.txt)
- McNeel’s legal README and the embedded component notices come from the version-matched source. The additional 6.x branch license is identified separately. [Version header](https://github.com/mcneel/opennurbs/blob/9c3108a0401ffe909f1fd621b8d941e5bea3bfb1/opennurbs_public_version.h) · [Historical README](https://github.com/mcneel/opennurbs/blob/9c3108a0401ffe909f1fd621b8d941e5bea3bfb1/readme.txt) · [6.x license](https://github.com/mcneel/opennurbs/blob/b844466e88fcf5a42c9d6d526abb3dcc44f939b5/LICENSE) · [zlib header](https://github.com/mcneel/opennurbs/blob/9c3108a0401ffe909f1fd621b8d941e5bea3bfb1/zlib/zlib.h) · [FreeType source](https://github.com/mcneel/opennurbs/blob/9c3108a0401ffe909f1fd621b8d941e5bea3bfb1/freetype263/include/freetype/freetype.h) · [MD5 source](https://github.com/mcneel/opennurbs/blob/9c3108a0401ffe909f1fd621b8d941e5bea3bfb1/opennurbs_md5.cpp)
- FreeType’s license options and full texts are from its 2.6.3 release. The module notices are preserved from the version-matched McNeel tree. [FreeType 2.6.3 documents](https://github.com/freetype/freetype/tree/44accb9e2e5b00696cf50a869b68afa2ce3dd389/docs)
