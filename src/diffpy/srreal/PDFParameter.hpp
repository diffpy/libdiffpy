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

/// A parameter of an analytic derivative of getPDF().
struct PDFParameter {
  std::string name;
  int site = -1;  // site index for parameters of one site, -1 otherwise
};

}  // namespace srreal
}  // namespace diffpy

#endif  // PDFPARAMETER_HPP_INCLUDED
