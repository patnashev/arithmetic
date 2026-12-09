#pragma once

#include <memory>
#include <vector>
#include <unordered_set>
#include <climits>

#include "exception.h"
#include "field.h"
#include "giant.h"

namespace arithmetic
{
    class NumModel;
    class SerializedModel;
    class ModelState;
    class ModelArithmetic;

    class ModType
    {
    public:
        static const int Default = 0;
        static const int Montgomery = 1;
        static const int Barrett = 2;
        static const int Special = 3;
        static const int Transform = 4;
    };


    class Arithmetic
    {
    public: // List of available arithmetics
        static std::vector<std::unique_ptr<Arithmetic>>& arithmetics();
        static Arithmetic* get(const std::string& name);
        static void print_arithmetics();

    protected: // Description
        std::string _name;
        std::string _version;
        std::string _author;
    public:
        const std::string& name() { return _name; }
        const std::string& version() { return _version; }
        const std::string& author() { return _author; }

    protected: // Limits
        int _max_int_mul = INT_MAX;
        int _max_max_const_mulby = INT_MAX;
    public:
        int max_int_mul() { return _max_int_mul; }
        int max_max_const_mulby() { return _max_max_const_mulby; }

    public: // Settings
        int next_transform = 0;
        double safety_margin = 0;
        int max_const_mulby = 3;
        bool will_error_check = false;
        int force_mod_type = ModType::Default;
        bool information_only = false;

    public: // Initialization
        virtual ModelState* create_state() = 0;
    };

    class ArithmeticCPU : public Arithmetic
    {
    public:
        int thread_count = 1;
        int spin_threads = 1;
        std::string instructions;

        std::vector<std::string> instruction_list;
    };

    class ArithmeticGPU : public Arithmetic
    {
    public:
        int device_id = 0;
    };


    class ModelFlags
    {
    public:
        static const int ARG1_TRANSFORM = 0x0001;
        static const int ARG1_PRESERVE = 0x0002;
        static const int ARG2_TRANSFORM = 0x0004;
        static const int ARG2_PRESERVE = 0x0008;
        static const int ARG3_TRANSFORM = 0x0010;
        static const int ARG3_PRESERVE = 0x0020;
        static const int ARG4_TRANSFORM = 0x0040;
        static const int ARG4_PRESERVE = 0x0080;

        static const int CONST_ADDIN = 0x0100; // add the constant to result
        static const int CONST_MULBY = 0x0200; // mul result by the constant
        inline static int CONST_MULBY_IF(bool cond) { return cond ? CONST_MULBY : 0; }

        static const int START_NEXT_TRANSFORM = 0x0400; // start the first pass of two-pass transform
        inline static int START_NEXT_TRANSFORM_IF(bool cond) { return cond ? START_NEXT_TRANSFORM : 0; }

        static const int NORMALIZE_NONEED = 0x2000;
        static const int NORMALIZE_DELAY = 0x4000;
        static const int NORMALIZE_FORCE = 0x8000;
        inline static int NORMALIZE_DELAY_IF(bool cond) { return cond ? NORMALIZE_DELAY : NORMALIZE_FORCE; }
        inline static int NORMALIZE_FORCE_IF(bool cond) { return cond ? NORMALIZE_FORCE : NORMALIZE_DELAY; }
    };

    class ModelState
    {
    protected:
        ModelState(Arithmetic* arithmetic) : _arithmetic(arithmetic)
        {
        }
    public:
        virtual ~ModelState()
        {
            done();
        }

    public:
        Arithmetic* arithmetic() { return _arithmetic; }
        virtual ModelState* thread_safe_clone() { throw NotImplementedException(); }
        virtual ModelArithmetic* create_arithmetic() = 0;
        virtual ModelArithmetic* create_careful_arithmetic() { return create_arithmetic(); }
        virtual ModelArithmetic* create_reliable_arithmetic() { return nullptr; }

        virtual void setup(uint64_t k, uint64_t b, uint64_t n, int64_t c) = 0;
        template<class T>
        void setup(uint64_t k, uint64_t b, uint64_t n, int64_t c, T&& factor)
        {
            _factor = std::forward<T>(factor);
            setup(k, b, n, c);
        }
        virtual void setup(const Giant& g) = 0;
        virtual void done() // Can be reused for another setup()
        {
            _N.reset();
            _factor.arithmetic().free(_factor);
        }

        virtual bool is_valid() { return (bool)_N; }
        Giant& N() { return *_N; }
        uint32_t fingerprint() { return _fingerprint; }
        std::string description() { return _description; }
        int transform_length() { return _transform_length; }
        virtual bool is_near_transform_limit(double pct) { return false; }
        virtual bool is_fast_conversion() { return false; }
        virtual double ops() { return 0; } // mul ops counter

        virtual void set_next_ops_carefully(int count) { }
        virtual void set_const_addin(int32_t a) { _const_addin = a; _const_postaddin = 0; }
        virtual void set_const_mulby(int32_t a) { RUNASSERT(abs(a) <= _arithmetic->max_const_mulby); _const_mulby = a; }
        virtual void set_const_postaddin(int32_t a) { _const_postaddin = a; _const_addin = 0; }
        int32_t const_addin() { return _const_addin; }
        int32_t const_mulby() { return _const_mulby; }
        int32_t const_postaddin() { return _const_postaddin; }

    protected:
        Arithmetic* _arithmetic;
        std::unique_ptr<Giant> _N;
        Giant _factor;

        uint32_t _fingerprint;
        std::string _description;
        int _transform_length;

        int32_t _const_addin = 0;
        int32_t _const_mulby = 1;
        int32_t _const_postaddin = 0;
    };

    class ModelArithmetic : public FieldArithmetic<NumModel>
    {
        friend class NumModel;
    protected:
        ModelArithmetic(ModelState* state) : _state(state) { }
    public:
        virtual ~ModelArithmetic() { }

        ModelState* state() { return _state; }
        Giant& N() { RUNASSERT(_state->is_valid()); return _state->N(); }
        virtual ModelArithmetic* carefully() { return this; }
        virtual bool is_careful() { return false; } // less optimized

    public:
        // Essential part
        using FieldArithmetic<NumModel>::alloc;
        using FieldArithmetic<NumModel>::free;
        using FieldArithmetic<NumModel>::copy;
        using FieldArithmetic<NumModel>::move;
        using FieldArithmetic<NumModel>::init;
        virtual void init(const Giant& a, NumModel& res) = 0;
        virtual void init(const SerializedModel& a, NumModel& res) = 0;
        virtual std::string to_string(const NumModel& a) = 0;
        virtual void to_Giant(const NumModel& a, Giant& res) = 0;
        virtual void serialize(const NumModel& a, std::vector<uint32_t>& res) = 0;
        virtual void transform(NumModel& a, NumModel& res) = 0;
        virtual void transform_for_fma(NumModel& a, NumModel& res) { transform(a, res); }
        virtual void untransform(NumModel& a, NumModel& res) = 0;
        using FieldArithmetic<NumModel>::cmp;
        virtual int cmp(const NumModel& a, const Giant& b) = 0;

        // Operations
        using FieldArithmetic<NumModel>::add;
        virtual void add(NumModel& a, NumModel& b, NumModel& res) { add(a, b, res, ModelFlags::NORMALIZE_DELAY); }
        virtual void add(NumModel& a, NumModel& b, NumModel& res, int options) = 0;
        using FieldArithmetic<NumModel>::sub;
        virtual void sub(NumModel& a, NumModel& b, NumModel& res) { sub(a, b, res, ModelFlags::NORMALIZE_DELAY); }
        virtual void sub(NumModel& a, NumModel& b, NumModel& res, int options) = 0;
        using FieldArithmetic<NumModel>::neg;
        using FieldArithmetic<NumModel>::mul;
        virtual void mul(NumModel& a, NumModel& b, NumModel& res) { mul(a, b, res, ModelFlags::ARG1_TRANSFORM | ModelFlags::ARG2_TRANSFORM | ModelFlags::START_NEXT_TRANSFORM); }
        virtual void mul(NumModel& a, NumModel& b, NumModel& res, int options) = 0;
        virtual void square(NumModel& a, NumModel& res) { mul(a, a, res, ModelFlags::ARG1_TRANSFORM | ModelFlags::START_NEXT_TRANSFORM); }
        virtual void square(NumModel& a, NumModel& res, int options) { mul(a, a, res, options); }

        // Composite part
        virtual void addsub(NumModel& a, NumModel& b, NumModel& res1, NumModel& res2, int options);
        virtual void addmul(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options);
        virtual void submul(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options);
        virtual void muladd(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options);
        virtual void mulsub(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options);
        virtual void mulmuladd(NumModel& a, NumModel& b, NumModel& c, NumModel& d, NumModel& res, int options);
        virtual void mulmulsub(NumModel& a, NumModel& b, NumModel& c, NumModel& d, NumModel& res, int options);

        // Optional part
        virtual void div(NumModel& a, NumModel& b, NumModel& res) override;
        virtual void div(NumModel& a, int32_t b, NumModel& res) override;
        virtual void gcd(NumModel& a, NumModel& b, NumModel& res) override;
        virtual void inv(NumModel& a, NumModel& n, NumModel& res) override;
        virtual void inv(NumModel& a, NumModel& res);
        virtual void mod(NumModel& a, NumModel& b, NumModel& res) override;

        //const NumModelWrapper wrap(NumModel a);

    protected:
        inline void* payload(const NumModel& a);
        inline void set_payload(void* a, NumModel& res);

    protected:
        ModelState* _state;
    };

    // Used by Task class
    class Reliable
    {
    public:
        virtual void reset()
        {
            _op = 0;
            _suspect_ops.clear();
            _restart_flag = false;
            _failure_flag = false;
        }
        virtual void check()
        {
        }
        virtual void restart(int op = 0)
        {
            _op = op;
            _restart_flag = false;
        }

        int op() { return _op; }
        const std::unordered_set<int>& suspect_ops() { return _suspect_ops; }
        bool restart_flag() { return _restart_flag; }
        bool failure_flag() { return _failure_flag; }

    protected:
        int _op = 0;
        std::unordered_set<int> _suspect_ops;
        bool _restart_flag = false;
        bool _failure_flag = false;

    };

    // A template for operation-level error check. Implementation in reliable.cpp
    template<class T>
    class ReliableModelArithmetic : public virtual T, public Reliable
    {
    public:
        ReliableModelArithmetic() { }
    public:
        virtual void set_error_check(bool error_check) = 0;
        virtual bool had_suspect_ops() = 0;
        virtual void clear_errors() = 0;

        virtual void mul(NumModel& a, NumModel& b, NumModel& res, int options) override;
        virtual void addmul(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options) override;
        virtual void submul(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options) override;
        virtual void muladd(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options) override;
        virtual void mulsub(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options) override;
        virtual void mulmuladd(NumModel& a, NumModel& b, NumModel& c, NumModel& d, NumModel& res, int options) override;
        virtual void mulmulsub(NumModel& a, NumModel& b, NumModel& c, NumModel& d, NumModel& res, int options) override;
    };


    class NumModel : public FieldElement<ModelArithmetic, NumModel>
    {
        friend class ModelArithmetic;
    protected:
        NumModel(ModelArithmetic* arithmetic, void* payload) : FieldElement<ModelArithmetic, NumModel>(*arithmetic), _payload(payload) { }
    public:
        NumModel(ModelArithmetic& arithmetic) : FieldElement<ModelArithmetic, NumModel>(arithmetic)
        {
            arithmetic.alloc(*this);
        }
        NumModel(ModelArithmetic* arithmetic) : FieldElement<ModelArithmetic, NumModel>(*arithmetic)
        {
            arithmetic->alloc(*this);
        }
        ~NumModel()
        {
            if (!empty())
                arithmetic().free(*this);
        }
        NumModel(const NumModel& a) : FieldElement<ModelArithmetic, NumModel>(a.arithmetic())
        {
            arithmetic().copy(a, *this);
        }
        NumModel(NumModel&& a) noexcept : FieldElement<ModelArithmetic, NumModel>(a.arithmetic())
        {
            arithmetic().move(std::move(a), *this);
        }

        NumModel& operator = (const NumModel& a)
        {
            arithmetic().copy(a, *this);
            return *this;
        }
        NumModel& operator = (NumModel&& a) noexcept
        {
            arithmetic().move(std::move(a), *this);
            return *this;
        }
        using FieldElement<ModelArithmetic, NumModel>::operator=;
        NumModel& operator = (const Giant& a)
        {
            arithmetic().init(a, *this);
            return *this;
        }
        NumModel& operator = (const SerializedModel& a)
        {
            arithmetic().init(a, *this);
            return *this;
        }

        std::string to_string() const
        {
            return arithmetic().to_string(*this);
        }
        Giant to_Giant() const
        {
            Giant res;
            arithmetic().to_Giant(*this, res);
            return res;
        }
        bool empty() const { return _payload == nullptr; }

        NumModel& operator /= (NumModel&& a)
        {
            *this *= a.inv();
            return *this;
        }
        using FieldElement<ModelArithmetic, NumModel>::operator/=;
        friend NumModel operator / (NumModel& a, NumModel& b)
        {
            NumModel t(b);
            t.inv();
            return a * std::move(t);
        }
        friend NumModel operator / (NumModel& a, NumModel&& b)
        {
            return a * std::move(b.inv());
        }
        friend NumModel operator / (NumModel&& a, NumModel& b)
        {
            NumModel res(std::move(a));
            res /= ((void*)&a == (void*)&b) ? res : b;
            return res;
        }
        friend NumModel operator / (NumModel&& a, NumModel&& b)
        {
            return std::move(a) * b.inv();
        }
        friend NumModel operator / (int32_t a, NumModel& b)
        {
            NumModel t(b);
            t.inv();
            return a * std::move(t);
        }
        friend NumModel operator / (int32_t a, NumModel&& b)
        {
            return a * std::move(b.inv());
        }
        friend Giant gcd(NumModel& a, Giant& b)
        {
            Giant res(b.arithmetic());
            res = a;
            res.gcd(b);
            return res;
        }
        NumModel& inv()
        {
            arithmetic().inv(*this, *this);
            return *this;
        }
        using FieldElement<ModelArithmetic, NumModel>::inv;
        friend NumModel inv(NumModel& a)
        {
            NumModel t(a);
            t.inv();
            return t;
        }
        friend NumModel inv(NumModel&& a)
        {
            return a.inv();
        }

    protected:
        void* _payload = nullptr;
    };

    inline void* ModelArithmetic::payload(const NumModel& a) { return a._payload; }
    inline void ModelArithmetic::set_payload(void* a, NumModel& res) { res._payload = a; }

    class SerializedModel
    {
    public:
        SerializedModel() { }

        void init(const uint32_t* data, size_t size) { _data.clear(); _data.insert(_data.end(), data, data + size); }
        SerializedModel& operator = (const NumModel& a)
        {
            a.arithmetic().serialize(a, _data);
            return *this;
        }
        void to_NumModel(NumModel& res) const
        {
            res.arithmetic().init(*this, res);
        }

    public:
        bool empty() const { return _data.empty(); }
        const uint32_t* data() const { return _data.data(); }
        size_t size() const { return _data.size(); }

    private:
        std::vector<uint32_t> _data;
    };
}
