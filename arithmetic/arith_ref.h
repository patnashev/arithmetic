#pragma once

#include <stack>

#include "arithmetic.h"

namespace arithmetic
{
#ifdef GMP
    class GMPState;

    class ArithmeticGMP : public ArithmeticCPU
    {
    public:
        ArithmeticGMP()
        {
            _name = "gmp";
            GMPArithmetic gmp;
            _version = "GMP library version " + gmp.version();
            _author = "Free Software Foundation, Inc";
        }

    public:
        virtual ModelState* create_state() override;
    };

    class GMPModelState : public ModelState
    {
        friend class ArithmeticGMP;
        friend class GMPModelArithmetic;
    protected:
        GMPModelState(ArithmeticGMP* arithmetic) : ModelState(arithmetic)
        {
        }

    public:
        ArithmeticGMP* arithmetic() { return static_cast<ArithmeticGMP*>(_arithmetic); }

        virtual void setup(uint64_t k, uint64_t b, uint64_t n, int64_t c) override;
        virtual void setup(const Giant& g) override;

        virtual double ops() override { return _op_count; }

        virtual ModelArithmetic* create_arithmetic();

    protected:
        GMPArithmetic _gmp;
        std::stack<std::unique_ptr<Giant>> _pool;
        int _op_count = 0;
    };

    class GMPModelArithmetic : public ModelArithmetic
    {
    public:
        GMPModelArithmetic(GMPModelState* state);
        virtual ~GMPModelArithmetic();

        GMPModelState& state() { return *static_cast<GMPModelState*>(_state); }
        virtual bool is_careful() override { return true; }

    public:
        // Essential part
        virtual void alloc(NumModel& a) override;
        virtual void free(NumModel& a) override;
        virtual void copy(const NumModel& a, NumModel& res) override;
        virtual void move(NumModel&& a, NumModel& res) override;
        virtual void init(int32_t a, NumModel& res) override;
        virtual void init(const std::string& a, NumModel& res) override;
        virtual void init(const Giant& a, NumModel& res) override;
        virtual void init(const SerializedModel& a, NumModel& res) override;
        virtual std::string to_string(const NumModel& a) override;
        virtual void to_Giant(const NumModel& a, Giant& res) override;
        virtual void serialize(const NumModel& a, std::vector<uint32_t>& res) override;
        virtual void transform(NumModel& a, NumModel& res) override;
        virtual void untransform(NumModel& a, NumModel& res) override;
        virtual int cmp(const NumModel& a, const NumModel& b) override;
        virtual int cmp(const NumModel& a, int32_t b) override;
        virtual int cmp(const NumModel& a, const Giant& b) override;

        // Operations
        using ModelArithmetic::add;
        virtual void add(NumModel& a, int32_t b, NumModel& res) override;
        virtual void add(NumModel& a, NumModel& b, NumModel& res, int options) override;
        using ModelArithmetic::sub;
        virtual void sub(NumModel& a, int32_t b, NumModel& res) override;
        virtual void sub(NumModel& a, NumModel& b, NumModel& res, int options) override;
        virtual void neg(NumModel& a, NumModel& res) override;
        using ModelArithmetic::mul;
        virtual void mul(NumModel& a, int32_t b, NumModel& res) override;
        virtual void mul(NumModel& a, NumModel& b, NumModel& res, int options) override;

        // Composite part
        using ModelArithmetic::addsub;
        using ModelArithmetic::addmul;
        using ModelArithmetic::submul;
        using ModelArithmetic::muladd;
        using ModelArithmetic::mulsub;
        using ModelArithmetic::mulmuladd;
        using ModelArithmetic::mulmulsub;

        // Optional part
        virtual void div(NumModel& a, NumModel& b, NumModel& res) override;
        virtual void div(NumModel& a, int32_t b, NumModel& res) override;
        virtual void gcd(NumModel& a, NumModel& b, NumModel& res) override;
        virtual void inv(NumModel& a, NumModel& n, NumModel& res) override;
        virtual void inv(NumModel& a, NumModel& res) override;
        virtual void mod(NumModel& a, NumModel& b, NumModel& res) override;

    protected:
        GMPArithmetic& gmp() { return state()._gmp; }
        std::stack<std::unique_ptr<Giant>>& pool() { return state()._pool; }

        inline Giant& to_giant(const NumModel& a) { return *(Giant*)payload(a); }
        inline void set_giant(Giant* a, NumModel& res) { set_payload(a, res); }
    };
#endif

}
