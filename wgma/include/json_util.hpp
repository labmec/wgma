#ifndef _JSON_UTIL_HPP_
#define _JSON_UTIL_HPP_
#include <nlohmann/json.hpp>
#include <complex>
#include <iostream>


namespace wgma::util{
  inline std::complex<double> ReadComplexValue(const nlohmann::json &obj, const std::string &key){
    const auto &val = obj.at(key);
    if(val.is_array()){
      if(val.size() < 1 || val.size() > 2){
        std::cerr<<__PRETTY_FUNCTION__<<"\nInvalid data for key "<<key<<std::endl;
        std::abort();
      }
      return val.size() == 2 ? std::complex<double>(val[0].get<double>(), val[1].get<double>())
        : std::complex<double>(val[0].get<double>(), 0);
    }
    return std::complex<double>(val.get<double>(), 0);
  }
}

namespace std {
    
  using json = nlohmann::json;
  template< class T > void to_json(json &j, const std::complex< T > &p) {
    j = json {p.real(), p.imag()};
  }
    
  template< class T > void from_json(const json &j, std::complex< T > &p) {
    if(j.is_number()){
      p = j.get<T>();
    }
    else{
      if(j.size()!=2){
        //error
      }
      p.real(j.at(0));
      p.imag(j.at(1));
    }
  }
}
#endif