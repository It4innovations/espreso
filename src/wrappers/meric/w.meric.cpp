
#include "w.meric.h"

#include <cstdio>

namespace espreso {

struct MERICWrapperData {
    // data
};

#ifdef HAVE_MERIC

void MERICWrapper::init()
{
    _data = new MERICWrapperData();
}

void MERICWrapper::start(const char* region)
{

}

void MERICWrapper::end(const char* region)
{

}

void MERICWrapper::finish()
{
    delete _data;
}

#else

void MERICWrapper::init()
{
    printf("MERIC::init\n");
}

void MERICWrapper::start(const char* region)
{
    printf("MERIC::start[%s]\n", region);
}

void MERICWrapper::end(const char* region)
{
    printf("MERIC::end[%s]\n", region);
}

void MERICWrapper::finish()
{
    printf("MERIC::finish\n");
}

#endif

}
