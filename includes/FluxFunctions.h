#ifndef FLUXFUNCTIONS_H
#define FLUXFUNCTIONS_H

template <class T>
class LinearFlux {
public:
    explicit LinearFlux(T advectionSpeed = T{1}) : a_(advectionSpeed) {}
    T computeFlux(T u) const { return a_ * u; }
    T speed() const { return a_; }

private:
    T a_;
};

#endif // FLUXFUNCTIONS_H
