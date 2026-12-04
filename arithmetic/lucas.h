#pragma once

#include "group.h"

namespace arithmetic
{
    class LucasV;

    class LucasVArithmetic : public DifferentialGroupArithmetic<LucasV>
    {
        friend class LucasV;
    public:
        using Element = LucasV;

    public:
        LucasVArithmetic(bool negativeQ = false) : _model(nullptr), _negativeQ(negativeQ) { }
        LucasVArithmetic(ModelArithmetic* model, bool negativeQ = false) : _model(model), _negativeQ(negativeQ) { }
        virtual ~LucasVArithmetic() { }

        virtual void copy(const LucasV& a, LucasV& res) override;
        virtual void move(LucasV&& a, LucasV& res) override;
        virtual void init(LucasV& res) override;
        virtual void init(const NumModel& P, LucasV& res);
        virtual void init(const NumModel& P, bool parity, LucasV& res);
        virtual void add(LucasV& a, LucasV& b, LucasV& a_minus_b, LucasV& res) override;
        virtual void add(LucasV& a, LucasV& b, LucasV& a_minus_b, LucasV& res, int options);
        virtual void add(LucasV& a, LucasV& b, int a_minus_b, LucasV& res, int options);
        virtual void dbl(LucasV& a, LucasV& res) override;
        virtual void dbl(LucasV& a, LucasV& res, int options);
        virtual void optimize(LucasV& a) override;

        ModelArithmetic* model() { return _model; }
        void set_model(ModelArithmetic* model) { _model = model; }
        bool negativeQ() { return _negativeQ; }

    private:
        ModelArithmetic* _model;
        bool _negativeQ;
    };

    class LucasV : public DifferentialGroupElement<LucasVArithmetic, LucasV>
    {
        friend class LucasVArithmetic;
    public:
        using Arithmetic = LucasVArithmetic;

    public:
        LucasV(LucasVArithmetic& arithmetic) : DifferentialGroupElement<LucasVArithmetic, LucasV>(arithmetic), _V(new NumModel(arithmetic.model()))
        {
            arithmetic.init(*this);
        }
        template<class T>
        LucasV(LucasVArithmetic& arithmetic, T&& P, bool parity = true) : DifferentialGroupElement<LucasVArithmetic, LucasV>(arithmetic), _V(new NumModel(arithmetic.model()))
        {
            *_V = std::forward<T>(P);
            _parity = parity;
        }
        /*LucasV(LucasVArithmetic& arithmetic, gwnum a) : DifferentialGroupElement<LucasVArithmetic, LucasV>(arithmetic), _V(new GWNumWrapper(arithmetic.model(), a))
        {
        }*/
        ~LucasV()
        {
        }
        LucasV(const LucasV& a) : DifferentialGroupElement<LucasVArithmetic, LucasV>(a.arithmetic()), _V(new NumModel(a.arithmetic().model()))
        {
            arithmetic().init(a.V(), a.parity(), *this);
        }
        LucasV(LucasV&& a) noexcept : DifferentialGroupElement<LucasVArithmetic, LucasV>(a.arithmetic()), _V(std::move(a._V)), _parity(a._parity)
        {
        }

        LucasV& operator = (const LucasV& a)
        {
            arithmetic().copy(a, *this);
            return *this;
        }
        LucasV& operator = (LucasV&& a) noexcept
        {
            arithmetic().move(std::move(a), *this);
            return *this;
        }

        LucasV& operator = (const NumModel& P)
        {
            arithmetic().init(P, *this);
            return *this;
        }
        friend bool operator == (const LucasV& a, const LucasV& b)
        {
            return a.V() == b.V();
        }
        friend bool operator != (const LucasV& a, const LucasV& b)
        {
            return a.V() != b.V();
        }

        NumModel& V() { return *_V; }
        const NumModel& V() const { return *_V; }
        bool& parity() { return _parity; }
        const bool& parity() const { return _parity; }

    private:
        std::unique_ptr<NumModel> _V;
        bool _parity;
    };

    class LucasUV;

    class LucasUVArithmetic : public GroupArithmetic<LucasUV>
    {
        friend class LucasUV;
    public:
        using Element = LucasUV;
        static const int LUCASADD_OPTIMIZE = 0x100000;
        static const int LUCASADD_NEGATIVE = 0x200000;

    public:
        LucasUVArithmetic(ModelArithmetic* model, bool negativeQ = false) : _model(model), _negativeQ(negativeQ)
        {
        }
        // necessary for init_small(), init(Vn, Vn1, res), add(), dbl_add_small()
        template<class T>
        LucasUVArithmetic(ModelArithmetic* model, T&& P, bool negativeQ = false) : _model(model), _negativeQ(negativeQ)
        {
            Giant gP;
            gP = P;
            int intP = (gP.size() == 1 ? (int)*gP.data() : 0);
            if (intP > 0 && intP < (model->state()->arithmetic()->max_int_mul() - 4)/intP)
            {
                int D = intP*intP - (negativeQ ? -4 : 4);
                _UV_small.emplace_back(0, 2, 0);
                _UV_small.emplace_back(1, intP, D);
                while (true)
                {
                    int U = (_UV_small.back().V + intP*_UV_small.back().U)/2;
                    int V = (intP*_UV_small.back().V + D*_UV_small.back().U)/2;
                    if (U > model->state()->arithmetic()->max_int_mul()/D)
                        break;
                    _UV_small.emplace_back(U, V, D*U);
                }
            }
            else
            {
                _P.reset(new NumModel(model));
                *_P = std::forward<T>(P);
                _D.reset(new NumModel(model));
                model->state()->set_const_addin(negativeQ ? 4 : -4);
                model->carefully()->square(*_P, *_D, ModelFlags::CONST_ADDIN);
            }
            
        }
        virtual ~LucasUVArithmetic() { }

        virtual void copy(const LucasUV& a, LucasUV& res) override;
        virtual void move(LucasUV&& a, LucasUV& res) override;
        virtual void init(LucasUV& res) override;
        virtual void init(NumModel& P, LucasUV& res);
        virtual void init(NumModel& U, NumModel& V, bool parity, LucasUV& res);
        virtual void init(NumModel& U, NumModel& V, bool parity, bool halved, LucasUV& res);
        virtual void init_small(int index, LucasUV& res);
        virtual void init(LucasV& Vn, LucasV& Vn1, LucasUV& res);
        virtual void add(LucasUV& a, LucasUV& b, LucasUV& res) override;
        virtual void sub(LucasUV& a, LucasUV& b, LucasUV& res) override;
        virtual void add(LucasUV& a, LucasUV& b, LucasUV& res, int options);
        virtual void neg(LucasUV& a, LucasUV& res) override;
        virtual void dbl(LucasUV& a, LucasUV& res) override;
        virtual void dbl(LucasUV& a, LucasUV& res, int options);
        virtual void dbl_add_small(LucasUV& a, int index, LucasUV& res, int options);
        virtual void mul(LucasUV& a, Giant& b, LucasUV& res);
        virtual void mul(LucasUV& a, int W, std::vector<int16_t>& naf_w, LucasUV& res) override;
        virtual void optimize(LucasUV& a);

        ModelArithmetic* model() { return _model; }
        void set_model(ModelArithmetic* model) { _model = model; }
        bool negativeQ() { return _negativeQ; }
        int max_small() { if (_D) return 1; return (int)_UV_small.size() - 1; }

    private:
        void force_optimize(LucasUV& a);

    private:
        ModelArithmetic* _model;
        std::unique_ptr<NumModel> _P;
        std::unique_ptr<NumModel> _D;
        std::unique_ptr<NumModel> _invD;
        std::unique_ptr<NumModel> _half;
        std::unique_ptr<NumModel> _half_fma;
        std::unique_ptr<NumModel> _tmp;
        std::unique_ptr<NumModel> _tmp2;

        bool _negativeQ;
        struct LucasUV_small
        {
            int U, V, DU;
            LucasUV_small(int U, int V, int DU) { this->U = U; this->V = V; this->DU = DU; }
        };
        std::vector<LucasUV_small> _UV_small;
    };

    class LucasUV : public GroupElement<LucasUVArithmetic, LucasUV>
    {
        friend class LucasUVArithmetic;
    public:
        using Arithmetic = LucasUVArithmetic;

    public:
        LucasUV(LucasUVArithmetic& arithmetic) : GroupElement<LucasUVArithmetic, LucasUV>(arithmetic), _U(new NumModel(arithmetic.model())), _V(new NumModel(arithmetic.model())), _parity(false)
        {
            //arithmetic.init(*this);
        }
        template<class T>
        LucasUV(LucasUVArithmetic& arithmetic, T&& P) : GroupElement<LucasUVArithmetic, LucasUV>(arithmetic), _U(new NumModel(arithmetic.model())), _V(new NumModel(arithmetic.model())), _parity(true)
        {
            V() = std::forward<T>(P);
            arithmetic.init(V(), *this);
        }
        template<class TU, class TV>
        LucasUV(LucasUVArithmetic& arithmetic, TU&& U, TV&& V, bool parity, bool halved = false) : GroupElement<LucasUVArithmetic, LucasUV>(arithmetic), _U(new NumModel(arithmetic.model())), _V(new NumModel(arithmetic.model())), _parity(parity)
        {
            U() = std::forward<TU>(U);
            V() = std::forward<TV>(V);
            if (!halved)
                arithmetic.init(U(), V(), parity, halved, *this);
        }
        ~LucasUV()
        {
        }
        LucasUV(const LucasUV& a) : GroupElement<LucasUVArithmetic, LucasUV>(a.arithmetic()), _U(new NumModel(a.arithmetic().model())), _V(new NumModel(a.arithmetic().model()))
        {
            arithmetic().copy(a, *this);
        }
        LucasUV(LucasUV&& a) noexcept : GroupElement<LucasUVArithmetic, LucasUV>(a.arithmetic())
        {
            arithmetic().move(std::move(a), *this);
        }

        LucasUV& operator = (const LucasUV& a)
        {
            arithmetic().copy(a, *this);
            return *this;
        }
        LucasUV& operator = (LucasUV&& a) noexcept
        {
            arithmetic().move(std::move(a), *this);
            return *this;
        }

        friend bool operator == (const LucasUV& a, const LucasUV& b)
        {
            return a.U() == b.U() && a.V() == b.V();
        }
        friend bool operator != (const LucasUV& a, const LucasUV& b)
        {
            return a.U() != b.U() || a.V() != b.V();
        }

        NumModel& U() { return *_U; }
        const NumModel& U() const { return *_U; }
        NumModel& V() { return *_V; }
        const NumModel& V() const { return *_V; }
        bool parity() const { return _parity; }

    private:
        std::unique_ptr<NumModel> _U;
        std::unique_ptr<NumModel> _V;
        std::unique_ptr<NumModel> _DU;
        bool _parity;
    };
}
