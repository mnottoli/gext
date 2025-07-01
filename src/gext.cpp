#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>

extern "C" {
  struct extrapolator_type {
    void* data;
  };

  void c_test(extrapolator_type* e);

  void c_init_extrapolator(extrapolator_type* e, int q, int fitting, int* error);
  void c_guess_c(extrapolator_type* e, const double* descriptor, int nd, double* c, int nbas, int nocc, int* error);
  void c_load_c(extrapolator_type* e, const double* descriptor, int nd, const double* c, int nbas, int nocc, int* error);
  void c_free_extrapolator(extrapolator_type* e, int* error);
};

namespace py = pybind11;
using namespace pybind11::literals;
using array_f_t = py::array_t<double, py::array::f_style | py::array::forcecast>;

class Extrapolator {
public:
  Extrapolator(int q, int fitting = 0) {
    int err;
    c_init_extrapolator(&e, q, fitting, &err);
    if (err != 0) throw std::runtime_error("Initialization failed with code " + std::to_string(err));
  }

  ~Extrapolator() {
    int err;
    c_free_extrapolator(&e, &err);
  }

  array_f_t guess_c(array_f_t descriptor) {
    array_f_t c({nbas, nocc});
    int err;
    c_guess_c(&e, descriptor.data(), descriptor.shape(0), c.mutable_data(), c.shape(0), c.shape(1), &err);
    if (err != 0) throw std::runtime_error("Guessing failed with code " + std::to_string(err));
    return c;
  }

  void load_c(array_f_t descriptor, array_f_t c) {
    int err;
    this->nbas = c.shape(0);
    this->nocc = c.shape(1);
    c_load_c(&e, descriptor.data(), descriptor.shape(0), c.data(), c.shape(0), c.shape(1), &err);
    if (err != 0) throw std::runtime_error("Data loading failed with code " + std::to_string(err));
  }

  void test() {
    c_test(&e);
  }

private:
  extrapolator_type e;
  int nocc, nbas;
};

PYBIND11_MODULE(gext, m) {
  py::class_<Extrapolator>(m, "Extrapolator")
    .def(py::init<int, int>(), py::arg("q"), py::arg("fitting") = 0)
    .def("guess_c", &Extrapolator::guess_c)
    .def("load_c", &Extrapolator::load_c)
    .def("test", &Extrapolator::test);
}
