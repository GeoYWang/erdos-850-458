/* Minimal prototypes for the system libgmp (no gmp.h installed here). Layout matches GMP's __mpz_struct. */
typedef struct { int _mp_alloc; int _mp_size; void *_mp_d; } __mpz_struct;
typedef __mpz_struct mpz_t[1];
void __gmpz_init(mpz_t); void __gmpz_clear(mpz_t);
void __gmpz_set_ui(mpz_t, unsigned long); void __gmpz_set(mpz_t, const mpz_t);
void __gmpz_mul_ui(mpz_t, const mpz_t, unsigned long);
void __gmpz_sub_ui(mpz_t, const mpz_t, unsigned long); void __gmpz_add_ui(mpz_t, const mpz_t, unsigned long);
int __gmpz_divisible_ui_p(const mpz_t, unsigned long); void __gmpz_divexact_ui(mpz_t, const mpz_t, unsigned long);
int __gmpz_cmp_ui(const mpz_t, unsigned long); char *__gmpz_get_str(char*, int, const mpz_t);
