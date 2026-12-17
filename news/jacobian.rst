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
  * for a site, the position ``x``, ``y``, ``z``, the displacements
    ``uiso`` and ``u11`` to ``u23``, and ``occupancy``.

  ``hasPDFDerivative`` tells whether a parameter is available for the
  current calculation. A ``PDFVariable`` lists the parameters that change
  together and their rates of change. This lets you request one derivative
  for a shared variable, such as the edge of a cubic cell.
  With a CUDA kernel, the pair sums for derivatives also run on the device
  when no pair mask is set.
