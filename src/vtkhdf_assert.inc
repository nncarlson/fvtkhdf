
#ifdef NDEBUG
# define ASSERT(condition, message) !! assert( condition )
#else
# define ASSERT(condition, message) if(.not.(condition)) call vtkhdf_assert(__FILE__,__LINE__,message)
#endif

#define INSIST(condition, message) if(.not.(condition)) call vtkhdf_assert(__FILE__,__LINE__,message)
