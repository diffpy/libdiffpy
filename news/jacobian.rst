**Added:**

* After calling ``eval()``, use ``PDFCalculator::getPDFDerivatives`` to
  compute analytic derivatives of ``getPDF()`` on the same r-grid.
  Re-evaluate after editing the structure, switching evaluators or
  changing the parallel partition.
  The Jeong model supports ``delta1``, ``delta2``, ``qbroad`` and
  ``qbroad_seperable``. The constant model supports ``width``.
  Use ``PDFCalculator::hasPDFDerivative`` to check whether a parameter is
  available for the current calculation.
