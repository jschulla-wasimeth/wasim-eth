#ifndef _WASIMH_
#define _WASIMH_



//artificial change to set the new version label in svn

#if defined __TIME__ 
#define _wasimuzr_version_english_ "Richards 11.03.00, last change: December, 08, 2026 15:42 compiled at " __DATE__ ", " __TIME__ 
#define _wasim_version_english_    "Topmodel 11.03.00, last change: December, 08, 2026 15:42 compiled at " __DATE__ ", " __TIME__ 
#else																		   
#define _wasim_version_english_    "Topmodel 11.03.00, last change: December, 08, 2026 15:42"
#define _wasimuzr_version_english_ "Richards 11.03.00, last change: December, 08, 2026 15:42"
#endif


void SetSignalAbfangfunktion();
void SetSignalDefaults();

#endif

