#pragma once
#include <concepts>

namespace units
{
template<typename T,typename Derived>
struct base {
    T value;

    static_assert(std::is_arithmetic_v<T>,"PhysConst::units::base template must use a built-in integral or floating-point type");

// Prevent derived classes from getting their own synthesized comparisons

    void operator+=(const Derived& other)
    {
            static_cast<Derived&>(*this).value += other.value;
    }
    void operator-=(const Derived& other)
    {
            static_cast<Derived&>(*this).value -= other.value;
    }
    friend auto operator<=>(const Derived& lhs,const Derived& rhs)
    {
    return lhs.value <=> rhs.value;
    }
    friend bool operator==(const Derived& lhs,const Derived& rhs)
    {
    return lhs.value == rhs.value;
    }
};

// Temperature
static inline constexpr double freeze_point = 273.15;
struct Celsius;
struct Kelvin
        : base<double,Kelvin> {
                Kelvin(const Celsius& c);
                explicit Kelvin(const double in) { value = in; };
        };
struct Celsius
        : base<double,Celsius> {
                Celsius(const Kelvin& k)
                {
                        value = k.value - freeze_point;
                };
                explicit Celsius(const double in) {value = in;};
        };
inline Kelvin::Kelvin(const Celsius& c) { value = c.value + freeze_point; };
struct TempDiff
        : base<double,TempDiff> {
                TempDiff(const Kelvin &c) : base() {value = c.value; };
                TempDiff(const Celsius &c) : base() {value = c.value; };
                explicit TempDiff(const double in) : base() { value = in; };
        };


//depths
struct Milimetres
: base<double,Milimetres> {};
struct Metres
: base<double,Metres> {};

// depth / time
struct m_per_s
        : base<double,m_per_s> {};

// mass
struct Kg_per_m3
: base<double,Kg_per_m3> {};
using DensitySI = Kg_per_m3;


// pressure
struct Pa
: base<double,Pa> {};

// Lapse rate
struct Degree_per_metre
: base<double,Degree_per_metre> {};
using LapseRateSI = Degree_per_metre;

// Energy rate
struct Watts_per_m2
: base<double,Watts_per_m2> {};
};
