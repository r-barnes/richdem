/**
  @file
  @brief Sends objects between MPI processes

  Richard Barnes (rbarnes@umn.edu), 2015
*/
#pragma once

#include <mpi.h>

#include <cereal/archives/binary.hpp>
#include <cereal/types/string.hpp>
#include <cereal/types/vector.hpp>

#ifdef _OPENMP
#include <omp.h>
#endif

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace richdem {

/**
  @brief All of the MPI processes. Only make one, at the start of the program.

  Work is divided into numbered items. Item `i` belongs to process `i%size()`. Process
  0 also gathers everyone's items and scatters items to everyone.

  Every process knows which messages to expect, from whom, and in which order.
  Therefore, there are no tags, no probing, and no messages from "any" process. MPI
  aborts the program if it encounters an error.
*/
class Communicator {
 public:
  Communicator(int &argc, char **&argv){
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &my_rank);
    MPI_Comm_size(MPI_COMM_WORLD, &my_size);

    //The processes already keep all of the cores busy. If each also started a thread
    //per core, they'd slow each other down. An explicit OMP_NUM_THREADS is respected.
    #ifdef _OPENMP
    if(std::getenv("OMP_NUM_THREADS")==nullptr){
      omp_set_num_threads(1);
    }
    #endif
  }

  ~Communicator(){ MPI_Finalize(); }

  Communicator(const Communicator &) = delete;
  Communicator &operator=(const Communicator &) = delete;

  ///Identifies this process
  int rank() const { return my_rank; }

  ///Number of processes
  int size() const { return my_size; }

  ///Number of bytes this process has sent
  uint64_t bytes_sent() const { return total_bytes_sent; }

  ///End all of the processes. Otherwise, they'd wait forever for one which failed.
  [[noreturn]] void abort() const {
    MPI_Abort(MPI_COMM_WORLD, 1);
    std::abort(); //MPI_Abort() doesn't return, but isn't marked as such
  }

  ///Which of `count` items belong to this process
  std::vector<size_t> my_items(const size_t count) const {
    std::vector<size_t> ret;
    for(size_t i=my_rank;i<count;i+=my_size)
      ret.push_back(i);
    return ret;
  }

  /**
    @brief Bring everyone's items to process 0. All processes must call this.

    @param[in] mine   This process's items, in the order of my_items()
    @param[in] count  Number of items belonging to all of the processes

    @return On process 0, all of the items. On other processes, nothing.
  */
  template<class T>
  std::vector<T> gather(std::vector<T> mine, const size_t count){
    if(mine.size()!=my_items(count).size()){
      throw std::invalid_argument("Tried to gather the wrong number of items!");
    }

    std::vector<T> all;
    if(my_rank==0){
      all.reserve(count);
      for(size_t i=0;i<count;i++)
        all.push_back(owner(i)==0 ? std::move(mine[i/my_size]) : receive<T>(owner(i)));
    } else {
      for(const auto &item: mine)
        send(item, 0);
    }
    return all;
  }

  /**
    @brief Give everyone their items. All processes must call this.

    @param[in] all    On process 0, all of the items. Ignored on other processes.
    @param[in] count  Number of items belonging to all of the processes

    @return This process's items, in the order of my_items()
  */
  template<class T>
  std::vector<T> scatter(std::vector<T> all, const size_t count){
    if(my_rank==0 && all.size()!=count){
      throw std::invalid_argument("Tried to scatter the wrong number of items!");
    }

    std::vector<T> mine;
    if(my_rank==0){
      for(size_t i=0;i<count;i++){
        if(owner(i)==0){
          mine.push_back(std::move(all[i]));
        } else {
          send(all[i], owner(i));
        }
      }
    } else {
      for(size_t i=0;i<my_items(count).size();i++)
        mine.push_back(receive<T>(0));
    }
    return mine;
  }

  ///Combine a value from each process using, e.g., MPI_SUM. The result is only
  ///meaningful on process 0.
  double reduce(const double value, const MPI_Op op) const {
    double ret = value;
    MPI_Reduce(&value, &ret, 1, MPI_DOUBLE, op, 0, MPI_COMM_WORLD);
    return ret;
  }

 private:
  int my_rank = 0;
  int my_size = 1;
  uint64_t total_bytes_sent = 0;

  //MPI counts bytes with an int. Larger messages are sent in pieces of this size.
  static constexpr uint64_t PIECE = 1<<30;

  int owner(const size_t item) const { return item%my_size; }

  ///Send an object, preceded by its size. Waits until it's safe to continue.
  template<class T>
  void send(const T &object, const int to){
    std::ostringstream ss(std::ios::binary);
    cereal::BinaryOutputArchive archive(ss);
    archive(object);
    const std::string bytes = ss.str();
    const uint64_t size     = bytes.size();
    MPI_Send(&size, 1, MPI_UINT64_T, to, 0, MPI_COMM_WORLD);
    for(uint64_t i=0;i<size;i+=PIECE)
      MPI_Send(bytes.data()+i, std::min(PIECE, size-i), MPI_BYTE, to, 0, MPI_COMM_WORLD);
    total_bytes_sent += sizeof(size)+size;
  }

  ///Wait for an object from a particular process
  template<class T>
  T receive(const int from) const {
    uint64_t size = 0;
    MPI_Recv(&size, 1, MPI_UINT64_T, from, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    std::string bytes(size, '\0');
    for(uint64_t i=0;i<size;i+=PIECE)
      MPI_Recv(&bytes[i], std::min(PIECE, size-i), MPI_BYTE, from, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    std::istringstream ss(bytes, std::ios::binary);
    T object;
    cereal::BinaryInputArchive archive(ss);
    archive(object);
    return object;
  }
};

}
