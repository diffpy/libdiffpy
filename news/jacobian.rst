**Added:**

* Use ``PDFCalculator::getPDFDerivatives`` to compute analytic derivatives
  of ``getPDF()`` on the same r-grid. Specify each ``PDFParameter`` by name
  and, for site parameters, a zero-based site index. Leave the index at
  ``-1`` for envelope, width and lattice parameters.

  * ``scale``, ``qdamp`` and ``spdiameter`` require only the corresponding
    built-in envelope (``scale``, ``qresolution`` or ``sphericalshape``).
    These derivatives are available even before calling ``eval()``.
  * The Jeong model supports ``delta1``, ``delta2``, ``qbroad`` and
    ``qbroad_seperable``. The constant model supports ``width``.
  * Atomic and periodic structures support Cartesian positions ``x``, ``y``,
    ``z`` and displacements ``uiso``, ``u11``, ``u22``, ``u33``, ``u12``,
    ``u13``, ``u23``. Off-diagonal elements vary in symmetric pairs.
    The ``uiso`` parameter shifts all three diagonal tensor entries together.
    With the Jeong and Debye-Waller models, displacement derivatives require
    positive isotropic displacement or a positive definite anisotropic tensor
    at the requested site. With constant width these derivatives are zero.
  * ``occupancy`` is available even at zero site occupancy. It requires
    positive total occupancy and, for ``PDFCalculator``, a nonzero average
    scattering factor. With crystal symmetry expansion, the only site
    parameters are ``occupancy`` and ``uiso``. They vary all symmetry
    positions of the indexed site in the asymmetric unit together.
  * Periodic and crystal structures support ``a``, ``b``, ``c``, ``alpha``,
    ``beta`` and ``gamma`` at fixed fractional coordinates and Cartesian
    displacements. Angle derivatives are per degree. With crystal symmetry
    expansion, all sites must be isotropic for lattice derivatives.
    If the baseline is named ``linear``, lattice and occupancy derivatives
    require the built-in ``LinearBaseline``.

  For width, site and lattice parameters, call ``eval()`` first and
  re-evaluate after editing the structure, switching evaluators or changing
  the parallel partition. The ``nosymmetry`` wrapper disables symmetry
  expansion and retains the source lattice. The ``nometa`` wrapper preserves
  parameter availability.
  Use ``PDFCalculator::hasPDFDerivative`` to check whether a parameter is
  available for the current calculation.

* ``DebyePDFCalculator`` now provides ``getPDFDerivatives`` and
  ``hasPDFDerivative`` for the same parameters. Derivatives hold the Q grid,
  pair range and each pair's precision cutoff fixed. At zero site occupancy,
  the occupancy derivative uses the pair cutoff for unit occupancy at that
  end. Pairs with two zero occupancies contribute zero. Changing ``rstep``
  resamples the derivatives without requiring another ``eval()``.
