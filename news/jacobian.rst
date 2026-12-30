**Added:**

* ``PDFCalculator::getPDFDerivatives`` and
  ``DebyePDFCalculator::getPDFDerivatives`` return analytic derivatives of
  ``getPDF()`` with respect to parameters of the model, so that a refinement
  can do without finite differences. A ``PDFParameter`` gives the name of a
  parameter and, for a parameter of one site, the site index:

  * ``scale``, ``qdamp`` and ``spdiameter`` of the built-in envelopes,
  * ``delta1``, ``delta2``, ``qbroad`` and ``qbroad_seperable`` of the Jeong
    peak width model, or ``width`` of the constant model,
  * the lattice parameters ``a``, ``b``, ``c``, ``alpha``, ``beta`` and
    ``gamma``,
  * for a site, the Cartesian position ``x``, ``y``, ``z``, the displacements
    ``uiso`` and ``u11`` to ``u23``, and ``occupancy``.

  ``hasPDFDerivative`` tells whether a parameter is available for the
  current calculation. A ``PDFVariable`` lists the parameters that change
  together and their rates of change. This lets you request one derivative
  for a shared variable, such as the edge of a cubic cell, or for a
  fractional coordinate, which moves a site along a lattice vector.
  Classes derived from the two calculators provide the envelope parameters
  only.
  With a CUDA kernel, the pair sums for derivatives also run on the device
  when no pair mask is set.

**Changed:**

* ``PDFCalculator`` and ``DebyePDFCalculator`` keep a copy of the structure
  they evaluated with the ``BASIC`` evaluator too, as they did with their
  default ``OPTIMIZED`` and with ``CHECK``. ``getPDFDerivatives`` compares
  it with the current structure and refuses one that was modified after
  ``eval()``. For structures of 1 to 1372 sites the copy took at most 0.2 %
  of the time of an evaluation.
* ``fftgtof`` builds its tables once for each padded length and shares them
  between threads. Each thread used to build its own. The results are the
  same.

**Fixed:**

* The symmetry copies of an isotropic site of a ``CrystalStructureAdapter``
  keep the displacement of the site. They used to get the tensor
  transformed by each symmetry operation, which is not isotropic when the
  cell angles do not agree with the operations. The PDF of such a structure
  changes, for example by 0.4 % of its highest peak for a sixfold axis in
  a cell with ``gamma`` of 119 degrees. A cell that agrees with its
  symmetry operations gives the same PDF as before, up to rounding.
* The ``OPTIMIZED`` and ``CHECK`` evaluators recalculate after
  ``setStructure``, also when parallel results are merged after it, and
  after ``setupParallelRun`` changes the partition. These calls reset or
  replace the value, but the evaluators went on to update it as if it
  belonged to the last structure. ``OPTIMIZED``, the default of
  ``PDFCalculator`` and ``DebyePDFCalculator``, could return a wrong result
  and ``CHECK`` throw ``logic_error``.
