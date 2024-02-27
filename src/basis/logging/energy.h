
#ifndef SRC_BASIS_LOGGING_ENERGY_H_
#define SRC_BASIS_LOGGING_ENERGY_H_

#include "verbosity.h"
#include "basis/containers/allocators.h"
#include "esinfo/ecfinfo.h"
#include "wrappers/meric/w.meric.h"

#include <cstddef>
#include <vector>

namespace espreso {

class Energy: public Verbosity<Energy, 'e'> {
public:
    Energy()
    {
        meric.init();
    }

    void initOutput()
    {

    }

    void start(const char* region, const char* section)
    {
        meric.start(region);
        regions.push_back(region);
    }

    void checkpoint(const char* region)
    {
        meric.end(regions.back());
        regions.pop_back();
        meric.start(region);
        regions.push_back(region);
    }

    void accumulated(const char* region)
    {

    }

    void end(const char* region)
    {
        meric.end(regions.back());
        regions.pop_back();
    }

    void param(const char* name, const int &value)
    {
        // do nothing
    }

    void param(const char* name, const long &value)
    {
        // do nothing
    }

    void param(const char* name, const long unsigned int &value)
    {
        // do nothing
    }

    void param(const char* name, const double &value)
    {
        // do nothing
    }

    void param(const char* name, const char* value)
    {
        // do nothing
    }

    void ln()
    {
        // do nothing
    }

    void nextLoadStep(int step)
    {
        // do nothing
    }

    void output(const char* msg, VerboseArg::COLOR color)
    {
        // do nothing
    }

    void error(const char* msg)
    {
        // do nothing
    }

    void finish()
    {
        meric.finish();
    }

protected:
    std::vector<const char*> regions;
    MERICWrapper meric;
};

}

#endif /* SRC_BASIS_LOGGING_ENERGY_H_ */
