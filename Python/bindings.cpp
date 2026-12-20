//==================================================================================================
// DCpack for Python. All fits, quadrature and temperature updates use the C++ implementation.
//==================================================================================================
#include "DC_mixing_matrix.h"

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

#include <algorithm>
#include <cstring>
#include <stdexcept>
#include <string>
#include <utility>

using namespace std;
namespace py = pybind11;
namespace dc = DC_mixing_matrix;
using Operator = dc::Mdc_representation;
using Array = py::array_t<double, py::array::c_style | py::array::forcecast>;

namespace {

//--------------------------------------------------------------------------------------------------
// NumPy inputs may be strided or unaligned. Return independent arrays so a temperature or
// mode change leaves earlier spectra and matrices available for comparison.
//--------------------------------------------------------------------------------------------------
vector<double> values(const Array &input, const string &name, bool scalar=false)
{
    if(input.ndim()!=1 && !(scalar && input.ndim()==0))
        throw invalid_argument(name + (scalar ? " must be a scalar or 1D array" : " must be a 1D array"));
    vector<double> result(input.size());
    if(!result.empty()) memcpy(result.data(),input.data(),input.nbytes());
    return result;
}

py::array_t<double> array_copy(const vector<double> &v)
{
    py::array_t<double> result(v.size());
    copy(v.begin(),v.end(),result.mutable_data());
    return result;
}

py::array_t<double> array_copy(const dc::Matrix &matrix)
{
    // Both photon operators and the coupled block are square.
    const py::ssize_t n=matrix.size();
    py::array_t<double> result({n,n});
    for(py::ssize_t i=0; i<n; ++i)
        copy(matrix[i].begin(),matrix[i].end(),result.mutable_data(i));
    return result;
}

const pair<string,dc::Mode> modes[] = {
    {"emissivity_only", dc::Mode::emissivity_only},
    {"emissivity_Y",    dc::Mode::emissivity_Y},
    {"gould",           dc::Mode::gould},
    {"full",            dc::Mode::full}
};

dc::Mode mode_from_name(const string &name)
{
    for(const auto &entry : modes) if(entry.first==name) return entry.second;
    throw invalid_argument("Choose emissivity_only, emissivity_Y, gould or full");
}

string mode_name(const Operator &op)
{
    for(const auto &entry : modes) if(entry.second==op.mode()) return entry.first;
    throw logic_error("Unknown DC mixing mode");
}

//--------------------------------------------------------------------------------------------------
// The thermal grid is the special case T_gamma/T_z = 1.
//--------------------------------------------------------------------------------------------------
Operator from_Tz(const Array &x, double theta_z, double Tg_Tz, const py::object &weights,
                 int order, const string &mode)
{
    Operator op(mode_from_name(mode));
    const auto grid=values(x,"Frequency grid");
    if(weights.is_none()) op.init_Tz(grid,theta_z,Tg_Tz,order);
    else op.init_Tz(grid,values(weights.cast<Array>(),"weights"),theta_z,Tg_Tz,order);
    return op;
}

py::object rate_arrays(const py::object &record, const vector<dc::Coefficients> &rates)
{
    py::array_t<double> H_DC(rates.size()), a_e(rates.size()), ae_over_theta(rates.size());
    for(size_t i=0; i<rates.size(); ++i)
    {
        H_DC.mutable_data()[i]=rates[i].H_DC;
        a_e.mutable_data()[i]=rates[i].a_e;
        ae_over_theta.mutable_data()[i]=rates[i].ae_over_theta;
    }
    return record(H_DC,a_e,ae_over_theta);
}

} // anonymous namespace

//==================================================================================================
// Python interface
//==================================================================================================
PYBIND11_MODULE(_core, m)
{
    using py::arg;
    const auto namedtuple=py::module_::import("collections").attr("namedtuple");
    const auto coefficients=namedtuple("Coefficients","H_DC a_e ae_over_theta",arg("module")="dcpack");
    const auto response=namedtuple("Response","photons soft hard matter",arg("module")="dcpack");
    m.attr("Coefficients")=coefficients;
    m.attr("Response")=response;
    m.attr("__version__")=DCPACK_VERSION;
    m.attr("y_cutoff")=dc::y_cutoff;

    m.def("coefficients",[coefficients](const Array &y, double theta_gamma) {
        const auto grid=values(y,"y",true);
        if(y.ndim()==0)
        {
            const auto r=dc::coefficients(grid[0],theta_gamma);
            return coefficients(r.H_DC,r.a_e,r.ae_over_theta);
        }
        vector<dc::Coefficients> rates;
        dc::setup_coefficients(grid,theta_gamma,rates);
        return rate_arrays(coefficients,rates);
    },arg("y"),arg("theta_gamma"),"Return H_DC, a_e and a_e/theta_gamma at a scalar or 1D y.");

    m.def("H_DC_Tz",py::vectorize(dc::H_DC_Tz),arg("x"),arg("theta_z"),arg("Tg_Tz"),
          "Return (T_gamma/T_z)^5 H_DC at y=x/(T_gamma/T_z).");

    py::class_<Operator>(m,"MixingMatrix","Double Compton operator on a fixed frequency grid.")
        .def(py::init([](const Array &y, double theta_gamma, const py::object &weights,
                         int order, const string &mode) {
            return from_Tz(y,theta_gamma,1.0,weights,order,mode);
        }),arg("y"),arg("theta_gamma"),py::kw_only(),arg("weights")=py::none(),
           arg("order")=1,arg("mode")="full")
        .def_static("from_Tz",&from_Tz,arg("x"),arg("theta_z"),arg("Tg_Tz"),py::kw_only(),
                    arg("weights")=py::none(),arg("order")=1,arg("mode")="full",
                    "Initialise on a reference grid x with optional weights for dx.")
        .def("set_mode",[](Operator &op, const string &name) {
            op.set_mode(mode_from_name(name));
        },arg("mode"),"Switch between emissivity_only, emissivity_Y, gould and full.")
        .def("update_temperature",&Operator::update_temperature,arg("theta_gamma"),
             "Recompute the matrix at fixed T_gamma/T_z.")
        .def("update_Tz",&Operator::update_Tz,arg("theta_z"),arg("Tg_Tz"),
             "Update both temperatures at fixed x.")
        .def("set_temperature_grid",[](Operator &op, const Array &temperatures) {
            op.set_temperature_grid(values(temperatures,"temperatures"));
        },arg("temperatures"),"Interpolate between theta_gamma knots. Pass [] for direct integration.")
        .def("Delta_n_over_G_from_Tz",[](const Operator &op, const Array &Delta_n_z) {
            return array_copy(op.data().Delta_n_over_G_from_Tz(values(Delta_n_z,"Delta_n_z")));
        },arg("Delta_n_z"),"Convert n - n_Pl(x) to (n - n_Pl(y))/G(y).")
        .def("apply",[response](const Operator &op, const Array &Delta_n_over_G, double Theta_e) {
            const auto rate=op.apply(values(Delta_n_over_G,"Delta_n_over_G"),Theta_e);
            return response(array_copy(rate.photons),array_copy(rate.soft),array_copy(rate.hard),
                            rate.matter);
        },arg("Delta_n_over_G"),arg("Theta_e")=0.0,
           "Return photon, soft, hard and matter rates per unit kappa_DC_z.")
        .def("coupled_matrix",[](const Operator &op, double kappa_DC_z, double T_z, double U_z_over_CV) {
            return array_copy(op.coupled_matrix(kappa_DC_z,T_z,U_z_over_CV));
        },arg("kappa_DC_z"),arg("T_z"),arg("U_z_over_CV"),
           "Return the coupled (N+1) by (N+1) operator for Delta n and Delta T_e.")
        .def_property_readonly("mode",&mode_name)
        .def_property_readonly("theta_gamma",[](const Operator &op) { return op.data().theta_gamma; })
        .def_property_readonly("Tg_Tz",[](const Operator &op) { return op.data().Tg_Tz; })
        .def_property_readonly("order",[](const Operator &op) { return op.data().order; })
        .def_property_readonly("rates",[coefficients](const Operator &op) {
            return rate_arrays(coefficients,op.data().rates);
        },"Coefficients active in the current mode, before reference scaling.")
        .def_property_readonly("x",[](const Operator &op) { return array_copy(op.data().x); })
        .def_property_readonly("y",[](const Operator &op) { return array_copy(op.data().y); })
        .def_property_readonly("w",[](const Operator &op) { return array_copy(op.data().w); })
        .def_property_readonly("M",[](const Operator &op) { return array_copy(op.data().M); })
        .def_property_readonly("M_soft",[](const Operator &op) { return array_copy(op.data().M_soft); })
        .def_property_readonly("B",[](const Operator &op) { return array_copy(op.data().B); })
        .def_property_readonly("E",[](const Operator &op) { return array_copy(op.data().E); })
        .def_property_readonly("E_soft",[](const Operator &op) { return array_copy(op.data().E_soft); })
        .def_property_readonly("Y_energy",[](const Operator &op) { return array_copy(op.data().Y_energy); });
}
