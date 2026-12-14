/*****************************************************************************
 *
 * libdiffpy         Complex Modeling Initiative
 *                   (c) 2026 The Trustees of Columbia University
 *                   in the City of New York.  All rights reserved.
 *
 * See AUTHORS.rst for a list of people who contributed.
 * See LICENSE.rst for license information.
 *
 *****************************************************************************/

#ifndef PDFPARAMETER_HPP_INCLUDED
#define PDFPARAMETER_HPP_INCLUDED

#include <string>

namespace diffpy {
namespace srreal {

/// Names a parameter for getPDFDerivatives().
struct PDFParameter {
  std::string name;
  /// Zero-based site index for a parameter of one site, otherwise -1.
  int site = -1;
};

}  // namespace srreal
}  // namespace diffpy

#endif  // PDFPARAMETER_HPP_INCLUDED
