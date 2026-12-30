// Row kernel of partA__align in doubles, same operands and form as the scalar loop; gap starts are bits for Pfast_path

PDPV_ATTR
static double PDPV_NAME( int n, const double * restrict p, double * restrict m, double * restrict c, unsigned char * restrict dir,
	const double * restrict gf2, const double * restrict fg2, const double * restrict og2,
	double fg1, double og1, double gf1, double gf1p, double mi )
{
	typedef double v_t __attribute__(( vector_size( PDPV_V * 8 ) ));
	typedef double vu_t __attribute__(( vector_size( PDPV_V * 8 ), aligned( 8 ), may_alias )); // unaligned access
	typedef __typeof__( (v_t){0} > (v_t){0} ) l_t;
	typedef signed char b_t __attribute__(( vector_size( PDPV_V ) ));
#define VLD( q ) ( (v_t)*(const vu_t *)(q) )
#define VST( q, v ) ( *(vu_t *)(q) = (vu_t)(v) )
#define VSEL( t, a, b ) ( (v_t)( ( (l_t)(a) & (t) ) | ( (l_t)(b) & ~(t) ) ) )
#define VSPLAT( x ) ( (x) - (v_t){0} )
	const v_t vfg1 = VSPLAT( fg1 ), vog1 = VSPLAT( og1 ), vgf1 = VSPLAT( gf1 ), vgf1p = VSPLAT( gf1p );
	v_t carry = VSPLAT( mi );
	double wm = 0.0, g, w;
	int j, d;

	for( j=1; j+PDPV_V-1<=n; j+=PDPV_V )
	{
		v_t pw = VLD( p + j - 1 ), mj = VLD( m + j ), h, s, a, b, u;
		l_t th, tv, hn, vn;
		b_t e;
		h = pw + VLD( og2 + j ) * vgf1p;
#if PDPV_V == 4
		a = __builtin_shufflevector( h, h, 0, 0, 2, 2 );
		s = VSEL( h > a, h, a );
		a = __builtin_shufflevector( s, s, 0, 1, 1, 1 );
		s = VSEL( s > a, s, a );
		a = __builtin_shufflevector( carry, s, 0, 4, 5, 6 );
		b = __builtin_shufflevector( s, s, 3, 3, 3, 3 );
#else
		a = __builtin_shufflevector( h, h, 0, 0 );
		s = VSEL( h > a, h, a );
		a = __builtin_shufflevector( carry, h, 0, 2 );
		b = __builtin_shufflevector( s, s, 1, 1 );
#endif
		a = VSEL( a > carry, a, carry ); // mi before each cell
		carry = VSEL( b > carry, b, carry );
		hn = ( h > a );
		u = a + VLD( fg2 + j - 1 ) * vgf1;
		th = ( u > pw );
		a = VSEL( th, u, pw );
		u = mj + vfg1 * VLD( gf2 + j );
		tv = ( u > a );
		a = VSEL( tv, u, a );
		u = pw + vog1 * VLD( gf2 + j - 1 );
		vn = ( u > mj );
		VST( m + j, VSEL( vn, u, mj ) );
		VST( c + j, VLD( c + j ) + a );
		wm = a[PDPV_V-1];
		e = __builtin_convertvector( ( th & PDP_H ) | ( tv & PDP_V ) | ( hn & PDP_HNEW ) | ( vn & PDP_VNEW ), b_t );
		memcpy( dir + j, &e, sizeof( b_t ) );
	}
	mi = carry[0];
	for( ; j<=n; j++ )
	{
		d = 0;
		w = p[j-1];
		if( ( g = mi + fg2[j-1] * gf1 ) > w ) { w = g; d |= PDP_H; }
		if( ( g = p[j-1] + og2[j] * gf1p ) > mi ) { mi = g; d |= PDP_HNEW; }
		if( ( g = m[j] + fg1 * gf2[j] ) > w ) { w = g; d |= PDP_V; }
		if( ( g = p[j-1] + og1 * gf2[j-1] ) > m[j] ) { m[j] = g; d |= PDP_VNEW; }
		c[j] += w;
		dir[j] = d;
		wm = w;
	}
	return( wm );
#undef VLD
#undef VST
#undef VSEL
#undef VSPLAT
}
