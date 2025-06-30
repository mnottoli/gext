#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <memory>

extern "C" {
  struct extrapolator_type {
    void* data;
  };

  void init_c(extrapolator_type* e, int q, int nocc, int nbas, int fitting, int* error);
  void extrapolate_c(extrapolator_type* e, const double* descriptor, double* guess_c, int nd, int* error);
  void load_data_c(extrapolator_type* e, const double* descriptor, const double* c, int nd, int* error);
  void free_c(extrapolator_type* e, int* error);
}

namespace py = pybind11;

class PyExtrapolator {
public:
  PyExtrapolator(int q, int nocc, int nbas, int fitting = 0) {
    int err;
    init_c(&e, q, nocc, nbas, fitting, &err);
    if (err != 0) throw std::runtime_error("Initialization failed.");
    this->nocc = nocc;
    this->nbas = nbas;
  }

  ~PyExtrapolator() {
    int err;
    free_c(&e, &err);
  }

  py::array_t<double> extrapolate(py::array_t<double> descriptor) {
    auto desc = descriptor.unchecked<1>();
    py::array_t<double> result({nbas, nocc});
    int err;
    extrapolate_c(&e, desc.data(0), result.mutable_data(), desc.shape(0), &err);
    if (err != 0) throw std::runtime_error("Extrapolate failed.");
    return result;
  }

  void load_data(py::array_t<double> descriptor, py::array_t<double> c) {
    auto desc = descriptor.unchecked<1>();
    auto coeff = c.unchecked<2>();
    int err;
    load_data_c(&e, desc.data(0), coeff.data(0), desc.shape(0), &err);
    if (err != 0) throw std::runtime_error("Load data failed.");
  }

private:
  extrapolator_type e;
  int nocc, nbas;
};

PYBIND11_MODULE(extrapolator, m) {
  py::class_<PyExtrapolator>(m, "Extrapolator")
    .def(py::init<int, int, int, int>(), py::arg("q"), py::arg("nocc"), py::arg("nbas"), py::arg("fitting") = 0)
    .def("extrapolate", &PyExtrapolator::extrapolate)
    .def("load_data", &PyExtrapolator::load_data);
}
