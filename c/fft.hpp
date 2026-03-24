#ifndef FFT_H
#define FFT_H
#include <cstdint>

template <typename Field>
class FFT {
    Field f;
    typedef typename Field::Element Element;

    uint32_t s;
    Element nqr;
    Element *roots;
    Element *powTwoInv;
    ThreadPool &threadPool;

    void reversePermutationInnerLoop(Element *a, uint64_t from, uint64_t to, uint32_t domainPow);
    void reversePermutation(Element *a, uint64_t n);
    void fftInnerLoop(Element *a, uint64_t from, uint64_t to, uint32_t s);
    void finalInverseInner(Element *a, uint64_t from, uint64_t to, uint32_t domainPow);

public:

    FFT(uint64_t maxDomainSize, uint32_t _nThreads = 0);
    ~FFT();
    void fft(Element *a, uint64_t n );
    void ifft(Element *a, uint64_t n );

    uint32_t log2(uint64_t n);
    inline Element &root(uint32_t domainPow, uint64_t idx) { return roots[ idx << (s-domainPow)]; }

    void printVector(Element *a, uint64_t n );

};

#include "fft.cpp"

#endif // FFT_H
