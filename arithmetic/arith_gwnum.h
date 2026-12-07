#pragma once

#include "arithmetic.h"

namespace arithmetic
{
    class GWState;
    //class GWNumWrapper;
    class CarefulGWArithmetic;

    class GWGiantsArithmetic : public GiantsArithmetic
    {
    public:
        GWGiantsArithmetic(void *gwdata, int capacity) : _gwdata(gwdata) { _capacity = capacity; }

        static GiantsArithmetic* alloc_gwgiants(void* gwdata, int capacity);

        virtual void alloc(Giant& a) override;
        virtual void alloc(Giant& a, int capacity) override;
        virtual void free(Giant& a) override;
        virtual void inv(Giant& a, Giant& n, Giant& res) override;

    private:
        void* _gwdata;
    };

#ifdef GMP
    class GWGMPArithmetic : public GMPArithmetic
    {
    public:
        GWGMPArithmetic(void *gwdata, int capacity) : _gwdata(gwdata) { _capacity = capacity; }

        virtual void alloc(Giant& a) override;
        virtual void alloc(Giant& a, int capacity) override;
        virtual void free(Giant& a) override;

    private:
        void* _gwdata;
    };
#endif


    class ArithmeticGW : public ArithmeticCPU
    {
    public:
        ArithmeticGW()
        {
            _name = "gwnum";
            _version = "GWnum library version " GWNUM_VERSION;
            _author = "George Woltman";

            _max_int_mul = (int)GWSMALLMUL_MAX;
            _max_max_const_mulby = GWMULBYCONST_MAX;

            instruction_list.assign({ "SSE2", "AVX", "FMA3", "AVX512F" });
        }

    public:
        bool large_pages = false;
        double polymult_safety_margin = 0;

    public:
        virtual ModelState* create_state() override;
    };

    class GWState : public ModelState
    {
        friend class ArithmeticGW;
    protected:
        GWState(ArithmeticGW* arithmetic) : ModelState(arithmetic)
        {
            gwinit(&handle);
        }

    public:
        ArithmeticGW* arithmetic() { return static_cast<ArithmeticGW*>(_arithmetic); }
        virtual ModelState* thread_safe_clone() override;
        virtual ModelArithmetic* create_arithmetic();
        virtual ModelArithmetic* create_careful_arithmetic();
        virtual ModelArithmetic* create_reliable_arithmetic();


        void init();
        virtual void setup(uint64_t k, uint64_t b, uint64_t n, int64_t c) override;
        virtual void setup(const Giant& g) override;
        void setup(int bitlen);
        virtual void done() override;

        virtual bool is_near_transform_limit(double pct) override { return gwnear_fft_limit(gwdata(), pct) == TRUE; }
        virtual double ops() override;

        virtual void set_next_ops_carefully(int count) override;
        virtual void set_const_addin(int32_t a) override { if (_const_addin == a) return; gwsetaddin(gwdata(), a); _const_addin = a; if (_const_postaddin) gwsetpostmulbyconstaddin(gwdata(), 0); _const_postaddin = 0; }
        virtual void set_const_mulby(int32_t a) override { if (gwdata()->mulbyconst == a) return; RUNASSERT(abs(a) <= _arithmetic->max_const_mulby); gwsetmulbyconst(gwdata(), a); _const_mulby = a; }
        virtual void set_const_postaddin(int32_t a) override { if (_const_postaddin == a) return; gwsetpostmulbyconstaddin(gwdata(), a); _const_postaddin = a; if (_const_addin) gwsetaddin(gwdata(), 0); _const_addin = 0; }

        gwhandle* gwdata() { return &handle; }
        void mod(arithmetic::Giant& res);

        gwhandle handle;
        std::unique_ptr<GiantsArithmetic> giants;
        int bit_length;
        std::unique_ptr<arithmetic::GWState> mod_gwstate;
    };

    class GWArithmetic : public ModelArithmetic
    {
        friend class PolyMult;
    protected:
        GWArithmetic(GWState* state, CarefulGWArithmetic *careful) : ModelArithmetic(state), _careful(careful) { }
    public:
        GWArithmetic(GWState* state);
        virtual ~GWArithmetic();

        GWState& state() { return *static_cast<GWState*>(_state); }
        virtual ModelArithmetic* carefully() override;

    public:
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

        virtual void addsub(NumModel& a, NumModel& b, NumModel& res1, NumModel& res2, int options) override;
        virtual void addmul(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options) override;
        virtual void submul(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options) override;
        virtual void muladd(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options) override;
        virtual void mulsub(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options) override;
        virtual void mulmuladd(NumModel& a, NumModel& b, NumModel& c, NumModel& d, NumModel& res, int options) override;
        virtual void mulmulsub(NumModel& a, NumModel& b, NumModel& c, NumModel& d, NumModel& res, int options) override;

        virtual void div(NumModel& a, NumModel& b, NumModel& res) override;
        virtual void div(NumModel& a, int32_t b, NumModel& res) override;
        virtual void gcd(NumModel& a, NumModel& b, NumModel& res) override;
        virtual void inv(NumModel& a, NumModel& n, NumModel& res) override;
        virtual void inv(NumModel& a, NumModel& res) override;
        virtual void mod(NumModel& a, NumModel& b, NumModel& res) override;

        //const GWNumWrapper wrap(gwnum a);

        gwhandle* gwdata() { return &state().handle; }
        Giant popg() { return Giant(*state().giants); }

    protected:
        inline gwnum to_gwnum(const NumModel& a) { return (gwnum)payload(a); }
        inline void set_gwnum(gwnum a, NumModel& res) { set_payload(a, res); }

    protected:
        CarefulGWArithmetic* _careful = nullptr;
    };

    class CarefulGWArithmetic : public GWArithmetic
    {
    public:
        CarefulGWArithmetic(GWState* state) : GWArithmetic(state, this) { }
        virtual ~CarefulGWArithmetic() { }

        virtual bool is_careful() override { return true; }

        using GWArithmetic::add;
        using GWArithmetic::sub;
        using GWArithmetic::mul;
        virtual void add(NumModel& a, int32_t b, NumModel& res) override;
        virtual void sub(NumModel& a, int32_t b, NumModel& res) override;
        virtual void add(NumModel& a, NumModel& b, NumModel& res, int options) override;
        virtual void sub(NumModel& a, NumModel& b, NumModel& res, int options) override;
        virtual void mul(NumModel& a, NumModel& b, NumModel& res, int options) override;
        virtual void addsub(NumModel& a, NumModel& b, NumModel& res1, NumModel& res2, int options) override;
        virtual void addmul(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options) override;
        virtual void submul(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options) override;
        virtual void muladd(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options) override;
        virtual void mulsub(NumModel& a, NumModel& b, NumModel& c, NumModel& res, int options) override;
        virtual void mulmuladd(NumModel& a, NumModel& b, NumModel& c, NumModel& d, NumModel& res, int options) override;
        virtual void mulmulsub(NumModel& a, NumModel& b, NumModel& c, NumModel& d, NumModel& res, int options) override;
    };

    class ReliableGWArithmetic : public ReliableModelArithmetic<GWArithmetic>
    {
    public:
        ReliableGWArithmetic(GWState* state) : GWArithmetic(state) { }

        virtual void set_error_check(bool error_check) override;
        virtual bool had_suspect_ops() override;
        virtual void clear_errors() override;

        double _max_roundoff = 0.4;
    };


    /*class GWNumWrapper : public GWNum
    {
    public:
        GWNumWrapper(GWArithmetic& gw, gwnum a) : GWNum(gw, a) { }
        GWNumWrapper(const GWNum& a) : GWNum(a.arithmetic(), a._gwnum) { }
        ~GWNumWrapper() { _gwnum = nullptr; }
        using GWNum::operator=;
        GWNum& operator = (GWNum&& a) noexcept override { *this = a; return *this; }
        //operator GWNum&&() = delete; // No effect, just a remainder
    };*/
}

int gwconvert(
    gwhandle *gwdata_s,	/* Handle initialized by gwsetup */
    gwhandle *gwdata_d,	/* Handle initialized by gwsetup */
    gwnum	s,
    gwnum	d);

int gwserialize(
    gwhandle *gwdata,   /* Handle initialized by gwsetup */
    gwnum s,            /* Source gwnum */
    uint32_t *array,    /* Array to contain the serialized value */
    int arraylen,	    /* Maximum size of the array */
    int *arrayused);    /* Size of the serialized value */

void gwdeserialize(
    gwhandle *gwdata,	    /* Handle initialized by gwsetup */
    const uint32_t *array,  /* Array containing the binary value */
    int arraylen,	        /* Length of the array */
    gwnum d);	    	    /* Destination gwnum */
