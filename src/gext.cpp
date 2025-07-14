#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>

extern "C" {
  struct extrapolator_type {
    void* data;
  };

  void c_init_extrapolator(extrapolator_type* e, int q, int nocc, int* error, int fitting, double eps, bool parallel_transport, bool retract_xy, bool verbose, bool debug);
  void c_guess_c(extrapolator_type* e, const double* descriptor, int nd, double* c, int nbas, int nocc, int* error);
  void c_load_c(extrapolator_type* e, const double* c, int nbas, int nocc, int* error);
  void c_load_xy(extrapolator_type* e, const double* c, int nbas, int nocc, const double* xy, int* error);
  void c_guess_xy(extrapolator_type* e, const double* descriptor, int nd, const double* c, int nbas, int nocc, double* xy, int* error);
  void c_load_descriptor(extrapolator_type* e, const double* descriptor, int nd, int* error);
  void c_load_descriptor(extrapolator_type* e, const double* descriptor, int nd, int* error);
  void c_free_extrapolator(extrapolator_type* e, int* error);
};

namespace py = pybind11;
using namespace pybind11::literals;
using array_f_t = py::array_t<double, py::array::f_style | py::array::forcecast>;

class Extrapolator {
public:
  Extrapolator(int q, int nocc, int fitting, double eps, bool parallel_transport, bool retract_xy, bool verbose, bool debug) {
    int err;
    this->nocc = nocc;
    c_init_extrapolator(&e, q, nocc, &err, fitting, eps, parallel_transport, retract_xy, verbose, debug);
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

  void load_descriptor(array_f_t descriptor) {
    int err;
    c_load_descriptor(&e, descriptor.data(), descriptor.shape(0), &err);
    if (err != 0) throw std::runtime_error("Data loading failed with code " + std::to_string(err));
  }

  void load_c(array_f_t c) {
    this->nbas = c.shape(0);
    int err;
    c_load_c(&e, c.data(), c.shape(0), c.shape(1), &err);
    if (err != 0) throw std::runtime_error("Data loading failed with code " + std::to_string(err));
  }

  void load_xy(array_f_t c, array_f_t xy) {
    int err;
    this->nbas = c.shape(0);
    c_load_xy(&e, c.data(), c.shape(0), this->nocc, xy.data(), &err);
    if (err != 0) throw std::runtime_error("Data loading failed with code " + std::to_string(err));
  }

  array_f_t guess_xy(array_f_t descriptor, array_f_t c) {
    array_f_t xy({(this->nbas-this->nocc)*this->nocc*2});
    int err;
    c_guess_xy(&e, descriptor.data(), descriptor.shape(0), c.data(), c.shape(0), this->nocc, xy.mutable_data(), &err);
    return xy;
  }


private:
  extrapolator_type e;
  int nocc, nbas;
};

PYBIND11_MODULE(gext, m) {
  py::class_<Extrapolator>(m, "Extrapolator")
    .def(py::init<int, int, int, double, bool, bool, bool, bool>(),
         py::arg("q"), py::arg("nocc"),
         py::arg("fitting") = 1,
         py::arg("eps") = 1e-4,
         py::arg("parallel_transport") = false,
         py::arg("retract_xy") = false,
         py::arg("verbose") = false,
         py::arg("debug") = false)
    .def("guess_c", &Extrapolator::guess_c)
    .def("load_c", &Extrapolator::load_c)
    .def("load_xy", &Extrapolator::load_xy)
    .def("guess_xy", &Extrapolator::guess_xy)
    .def("load_descriptor", &Extrapolator::load_descriptor);
}
