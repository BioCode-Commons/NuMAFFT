/* fast-mafft: crtolf FILE OUT copies FILE with CR as LF and prints "BLANKHEADERS HEADERS"; exit 2: I/O error, 3: NUL or non-ASCII byte, so the script uses tr and grep. */
#include <stdio.h>

int main( int argc, char *argv[] )
{
	static unsigned char buf[1<<20];
	size_t n, i;
	FILE *fp, *out;
	long nblank = 0, nheader = 0;
	int state = 0; /* 0: line start, 1: only blanks so far, 2: inside the line */
	unsigned char c;

	if( argc != 3 ) return( 2 );
	fp = fopen( argv[1], "rb" );
	if( fp == NULL ) return( 2 );
	out = fopen( argv[2], "wb" );
	if( out == NULL ) return( 2 );
	while( ( n = fread( buf, 1, sizeof( buf ), fp ) ) > 0 )
	{
		for( i=0; i<n; i++ )
		{
			c = buf[i];
			if( c == 0 || c >= 0x80 ) return( 3 );
			if( c == '\r' ) c = buf[i] = '\n';
			if( c == '\n' ) state = 0;
			else if( state != 2 )
			{
				if( c == ' ' || c == '\t' ) state = 1;
				else
				{
					if( state == 1 ) nblank += ( c == '>' );
					else nheader += ( c == '>' || c == '|' || c == '=' );
					state = 2;
				}
			}
		}
		if( fwrite( buf, 1, n, out ) != n ) return( 2 );
	}
	if( ferror( fp ) ) return( 2 );
	fclose( fp );
	if( fclose( out ) != 0 ) return( 2 );
	if( printf( "%ld %ld\n", nblank, nheader ) < 0 || fflush( stdout ) != 0 ) return( 2 );
	return( 0 );
}
