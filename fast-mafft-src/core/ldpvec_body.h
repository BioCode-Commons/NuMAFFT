// Row kernel of L__align11 in int32; mi is a prefix maximum, gap starts are kept as bits for Lfast_tracking

LDPV_ATTR
static int LDPV_NAME( int n, const int * restrict p, const int * restrict pr, int * restrict m, int * restrict c,
	unsigned char * restrict dir, int pen, int ex, int thr )
{
	typedef int v_t __attribute__(( vector_size( LDPV_V * 4 ) ));
	typedef int vu_t __attribute__(( vector_size( LDPV_V * 4 ), aligned( 4 ), may_alias )); // unaligned access
	typedef signed char b_t __attribute__(( vector_size( LDPV_V ) ));
#define VLD( q ) ( (v_t)*(const vu_t *)(q) )
#define VST( q, v ) ( *(vu_t *)(q) = (vu_t)(v) )
#define VSPLAT( x ) ( (x) - (v_t){0} )
#define VMAX( a, b ) ( { v_t _a = (a), _b = (b), _t = (v_t)( _a > _b ); ( _a & _t ) | ( _b & ~_t ); } )
#if LDPV_V == 8
	const v_t lane = { 1, 2, 3, 4, 5, 6, 7, 8 };
#else
	const v_t lane = { 1, 2, 3, 4 };
#endif
	const v_t vpen = VSPLAT( pen ), vex = VSPLAT( ex ), vthr = VSPLAT( thr ), vstep = VSPLAT( ex * LDPV_V );
	v_t ramp = lane * vex, carry = VSPLAT( p[0] - ex ), top = VSPLAT( -0x7fffffff );
	int j, best;

	for( j=1; j<=n; j+=LDPV_V )
	{
		v_t pw = VLD( p + j - 1 ), mj = VLD( m + j ), q, s, mi, g, w, th, tv;
		q = pw - ramp;
#if LDPV_V == 8
		s = VMAX( q, __builtin_shufflevector( q, q, 0, 0, 1, 2, 4, 4, 5, 6 ) );
		s = VMAX( s, __builtin_shufflevector( s, s, 0, 1, 0, 1, 4, 5, 4, 5 ) );
		s = VMAX( s, __builtin_shufflevector( s, s, 0, 1, 2, 3, 3, 3, 3, 3 ) );
		mi = VMAX( carry, __builtin_shufflevector( carry, s, 0, 8, 9, 10, 11, 12, 13, 14 ) );
		carry = VMAX( carry, __builtin_shufflevector( s, s, 7, 7, 7, 7, 7, 7, 7, 7 ) );
#else
		s = VMAX( q, __builtin_shufflevector( q, q, 0, 0, 1, 2 ) );
		s = VMAX( s, __builtin_shufflevector( s, s, 0, 1, 0, 1 ) );
		mi = VMAX( carry, __builtin_shufflevector( carry, s, 0, 4, 5, 6 ) );
		carry = VMAX( carry, __builtin_shufflevector( s, s, 3, 3, 3, 3 ) );
#endif
		mi += ramp;
		ramp += vstep;
		g = mi + vpen;
		th = (v_t)( g > pw );
		w = VMAX( g, pw );
		g = mj + vpen;
		tv = (v_t)( g > w );
		w = VMAX( g, w );
		VST( m + j, VMAX( mj, pw ) + vex );
		top = VMAX( top, w );
		VST( c + j, VLD( pr + j ) + VMAX( w, vthr ) );
#if LDPV_DIR
		{
			v_t d = ( th & LDP_H ) | ( tv & LDP_V ) | ( (v_t)( w < vthr ) & LDP_STOP )
			      | ( (v_t)( pw > mi ) & LDP_HNEW ) | ( (v_t)( pw > mj ) & LDP_VNEW );
			b_t e = __builtin_convertvector( d, b_t );
			memcpy( dir + j, &e, sizeof( b_t ) );
		}
#endif
	}
	best = top[0];
	for( j=1; j<LDPV_V; j++ ) if( top[j] > best ) best = top[j];
	return( best );
#undef VLD
#undef VST
#undef VSPLAT
#undef VMAX
}
