#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <climits>
#include <cstdint>
#include <iostream>
#include <limits>
#include <type_traits>
#include <utility>
#include <vector>
#include <tuple>

#ifdef _MSC_VER
#include <intrin.h>
#endif

namespace radix_heap {
namespace internal {

///Position of the highest set bit, counting from 1. `x` must not be 0.
inline size_t highest_bit(uint64_t x) {
#ifdef _MSC_VER
  unsigned long i;
  _BitScanReverse64(&i, x);
  return i + 1;
#else
  return 64 - __builtin_clzll(x);
#endif
}

///Position of the lowest set bit, counting from 1, or 0 if no bits are set
inline int lowest_bit(uint64_t x) {
#ifdef _MSC_VER
  unsigned long i;
  return _BitScanForward64(&i, x) ? static_cast<int>(i) + 1 : 0;
#else
  return __builtin_ffsll(x);
#endif
}

template<typename T>
inline size_t find_bucket(T x, T last) {
  static_assert(std::is_unsigned_v<T>);
  return x == last ? 0 : highest_bit(x ^ last);
}

template<typename KeyType, bool IsSigned> class encoder_impl_integer;

template<typename KeyType>
class encoder_impl_integer<KeyType, false> {
 public:
  typedef KeyType key_type;
  typedef KeyType unsigned_key_type;

  inline static constexpr unsigned_key_type encode(key_type x) {
    return x;
  }

  inline static constexpr key_type decode(unsigned_key_type x) {
    return x;
  }
};

template<typename KeyType>
class encoder_impl_integer<KeyType, true> {
 public:
  typedef KeyType key_type;
  typedef typename std::make_unsigned<KeyType>::type unsigned_key_type;

  inline static constexpr unsigned_key_type encode(key_type x) {
    return static_cast<unsigned_key_type>(x) ^
        (unsigned_key_type(1) << unsigned_key_type(std::numeric_limits<unsigned_key_type>::digits - 1));
  }

  inline static constexpr key_type decode(unsigned_key_type x) {
    return static_cast<key_type>
        (x ^ (unsigned_key_type(1) << (std::numeric_limits<unsigned_key_type>::digits - 1)));
  }
};

template<typename KeyType, typename UnsignedKeyType>
class encoder_impl_decimal {
public:
  typedef KeyType key_type;
  typedef UnsignedKeyType unsigned_key_type;

  inline static constexpr unsigned_key_type encode(key_type x) {
    return encode_bits(raw_cast<key_type, unsigned_key_type>(x));
  }

  inline static constexpr key_type decode(unsigned_key_type x) {
    return raw_cast<unsigned_key_type, key_type>
        (x ^ (((x >> (std::numeric_limits<unsigned_key_type>::digits - 1)) - 1) |
              (unsigned_key_type(1) << (std::numeric_limits<unsigned_key_type>::digits - 1))));
  }

 private:
  //Negative zero gets the key of zero, since the two are equal. Otherwise, -0.0 has a
  //lower key than 0.0, and pushing it after 0.0 has been popped breaks the heap. This
  //is done on the bits so that no compiler setting about signed zeros can undo it.
  inline static constexpr unsigned_key_type encode_bits(unsigned_key_type bits) {
    const unsigned_key_type sign = unsigned_key_type(1) << (std::numeric_limits<unsigned_key_type>::digits - 1);
    if(bits == sign){
      bits = 0;
    }
    return bits ^ ((-(bits >> (std::numeric_limits<unsigned_key_type>::digits - 1))) | sign);
  }

  template<typename T, typename U>
  union raw_cast {
   public:
    constexpr raw_cast(T t) : t_(t) {}
    operator U() const { return u_; }

   private:
    T t_;
    U u_;
  };
};

template<typename KeyType>
class encoder : public encoder_impl_integer<KeyType, std::is_signed<KeyType>::value> {};
template<>
class encoder<float> : public encoder_impl_decimal<float, uint32_t> {};
template<>
class encoder<double> : public encoder_impl_decimal<double, uint64_t> {};

template <typename UIntDecType>
class bucket_flags {
 public:
  typedef UIntDecType unsigned_key_type;

  bucket_flags() {clear();}

  void set_empty(size_t bucket) {
    assert(bucket <= num_buckets);

    if(bucket>0){ //Bucket 0 has no flag
      flags_ &= ~(unsigned_key_type(1) << (bucket - 1));
    }
  }

  void set_non_empty(unsigned int bucket) {
    assert(bucket <= num_buckets);

    if(bucket>0){
      flags_ |= unsigned_key_type(1) << (bucket - 1);
    }
  }

  void clear() {
    flags_ = 0;
  }

  size_t find_first_non_empty() const {
    return lowest_bit(flags_);
  }

  void swap(bucket_flags& a) {
    std::swap(flags_, a.flags_);
  }

private:
  unsigned_key_type flags_;
  constexpr static size_t num_buckets = (sizeof(flags_) == 8 ? 64 : 32);
};
}  // namespace internal



template<typename KeyType, typename EncoderType = internal::encoder<KeyType>>
class radix_heap {
 public:
  typedef KeyType key_type;
  typedef EncoderType encoder_type;
  typedef typename encoder_type::unsigned_key_type unsigned_key_type;

  radix_heap() : size_(0), last_(), buckets_() {
    buckets_min_.fill(std::numeric_limits<unsigned_key_type>::max());
  }

  void push(key_type key) {
    const unsigned_key_type x = encoder_type::encode(key);
    assert(last_ <= x);
    ++size_;
    const size_t k = internal::find_bucket(x, last_);
    buckets_[k].emplace_back(x);
    bucket_flags_.set_non_empty(k);
    buckets_min_[k] = std::min(buckets_min_[k], x);
  }

  key_type top() {
    pull();
    return encoder_type::decode(last_);
  }

  key_type min() const {
    assert(size_ > 0);

    const size_t i = bucket_flags_.find_first_non_empty() * buckets_[0].empty();
    return encoder_type::decode(buckets_min_[i]);
  }

  void pop() {
    pull();
    buckets_[0].pop_back();
    --size_;
  }

  size_t size() const {
    return size_;
  }

  bool empty() const {
    return size_ == 0;
  }

  void clear() {
    size_ = 0;
    last_ = key_type();
    for (auto &b : buckets_) b.clear();
    bucket_flags_.clear();
    buckets_min_.fill(std::numeric_limits<unsigned_key_type>::max());
  }

  void swap(radix_heap<KeyType, EncoderType> &a) {
    std::swap(size_, a.size_);
    std::swap(last_, a.last_);
    buckets_.swap(a.buckets_);
    buckets_min_.swap(a.buckets_min_);
    bucket_flags_.swap(a.bucket_flags_);
  }

 private:
  size_t size_;
  unsigned_key_type last_;
  std::array<std::vector<unsigned_key_type>,
             std::numeric_limits<unsigned_key_type>::digits + 1> buckets_;
  std::array<unsigned_key_type,
             std::numeric_limits<unsigned_key_type>::digits + 1> buckets_min_;

  internal::bucket_flags<unsigned_key_type> bucket_flags_;

  void pull() {
    assert(size_ > 0);
    if (!buckets_[0].empty()) return;

    const size_t i = bucket_flags_.find_first_non_empty();
    last_ = buckets_min_[i];

    for (unsigned_key_type x : buckets_[i]) {
      const size_t k = internal::find_bucket(x, last_);
      buckets_[k].emplace_back(x);
      bucket_flags_.set_non_empty(k);
      buckets_min_[k] = std::min(buckets_min_[k], x);
    }

    buckets_[i].clear();
    bucket_flags_.set_empty(i);
    buckets_min_[i] = std::numeric_limits<unsigned_key_type>::max();
  }
};

template<typename KeyType, typename ValueType, typename EncoderType = internal::encoder<KeyType>>
class pair_radix_heap {
 public:
  typedef KeyType key_type;
  typedef ValueType value_type;
  typedef EncoderType encoder_type;
  typedef typename encoder_type::unsigned_key_type unsigned_key_type;
  typedef typename std::vector<std::pair<key_type, value_type> >::const_iterator value_iterator;

  pair_radix_heap() : size_(0), last_(), buckets_() {
    buckets_min_.fill(std::numeric_limits<unsigned_key_type>::max());
  }

  void push(key_type key, const value_type &value) {
    const unsigned_key_type x = encoder_type::encode(key);
    assert(last_ <= x);
    ++size_;
    const size_t k = internal::find_bucket(x, last_);
    buckets_[k].emplace_back(x, value);
    bucket_flags_.set_non_empty(k);
    buckets_min_[k] = std::min(buckets_min_[k], x);
  }

  void push(key_type key, value_type &&value) {
    const unsigned_key_type x = encoder_type::encode(key);
    assert(last_ <= x);
    ++size_;
    const size_t k = internal::find_bucket(x, last_);
    buckets_[k].emplace_back(x, std::move(value));
    bucket_flags_.set_non_empty(k);
    buckets_min_[k] = std::min(buckets_min_[k], x);
  }

  template <class... Args>
  void emplace(key_type key, Args&&... args) {
    const unsigned_key_type x = encoder_type::encode(key);
    assert(last_ <= x);
    ++size_;
    const size_t k = internal::find_bucket(x, last_);
    buckets_[k].emplace_back(std::piecewise_construct,
                             std::forward_as_tuple(x), std::forward_as_tuple(args...));
    bucket_flags_.set_non_empty(k);
    buckets_min_[k] = std::min(buckets_min_[k], x);
  }

  key_type min_key() const {
    assert(size_ > 0);
    const size_t i = buckets_[0].empty() ? bucket_flags_.find_first_non_empty() : 0;
    assert(last_ <= buckets_min_[i]);
    return encoder_type::decode(buckets_min_[i]);
  }

  key_type top_key() {
    pull();
    return encoder_type::decode(last_);
  }

  value_type &top_value() {
    pull();
    return buckets_[0].back().second;
  }

  std::tuple<value_iterator, value_iterator> top_values() {
    pull();
    return std::forward_as_tuple(buckets_[0].cbegin(), buckets_[0].cend());
  }

  void pop() {
    pull();
    buckets_[0].pop_back();
    --size_;
  }

  void pop_top_values() {
      pull();
      size_ -= buckets_[0].size();
      buckets_[0].clear();
  }


  std::vector<std::pair<unsigned_key_type, value_type> > extract_top_values() {
    pull();
    std::vector<std::pair<unsigned_key_type, value_type> > vec;
    size_ -= buckets_[0].size();
    buckets_[0].swap(vec);
    return vec;
  }

  size_t size() const {
    return size_;
  }

  bool empty() const {
    return size_ == 0;
  }

  void clear() {
    size_ = 0;
    last_ = key_type();
    for (auto &b : buckets_) b.clear();
    buckets_min_.fill(std::numeric_limits<unsigned_key_type>::max());
    bucket_flags_.clear();
  }

  void swap(pair_radix_heap<KeyType, ValueType, EncoderType> &a) {
    std::swap(size_, a.size_);
    std::swap(last_, a.last_);
    bucket_flags_.swap(a.bucket_flags_);
    buckets_.swap(a.buckets_);
    buckets_min_.swap(a.buckets_min_);
  }

 private:
  size_t size_;
  unsigned_key_type last_;
  std::array<std::vector<std::pair<unsigned_key_type, value_type>>,
             std::numeric_limits<unsigned_key_type>::digits + 1> buckets_;
  std::array<unsigned_key_type,
             std::numeric_limits<unsigned_key_type>::digits + 1> buckets_min_;

  internal::bucket_flags<unsigned_key_type> bucket_flags_;

  void pull() {
    assert(size_ > 0);
    if (!buckets_[0].empty()) return;
    buckets_min_[0] = std::numeric_limits<unsigned_key_type>::max();

    const size_t i = bucket_flags_.find_first_non_empty();
    last_ = buckets_min_[i];

    for (size_t j = 0; j < buckets_[i].size(); ++j) {
      const unsigned_key_type x = buckets_[i][j].first;
      const size_t k = internal::find_bucket(x, last_);
      buckets_[k].emplace_back(std::move(buckets_[i][j]));
      bucket_flags_.set_non_empty(k);
      buckets_min_[k] = std::min(buckets_min_[k], x);
    }

    buckets_[i].clear();
    bucket_flags_.set_empty(i);
    buckets_min_[i] = std::numeric_limits<unsigned_key_type>::max();
  }
};
}  // namespace radix_heap
