
#include "w.meric.h"

#include <cstdio>

namespace espreso {

#ifdef HAVE_MERIC

#include <meric.h>

struct MERICWrapperData {
    // data
};

void MERICWrapper::init()
{
	MERIC_Init();
	//_data = new MERICWrapperData();
}

void MERICWrapper::start(const char* region)
{
	MERIC_MeasureStart(region);
}

void MERICWrapper::end(const char* region)
{
	MERIC_MeasureStop(region);
}

void MERICWrapper::finish()
{
	MERIC_Close();
	//delete _data;
}

#else

void MERICWrapper::init()
{
}

void MERICWrapper::start(const char* region)
{
}

void MERICWrapper::end(const char* region)
{
}

void MERICWrapper::finish()
{
}

#endif

}
