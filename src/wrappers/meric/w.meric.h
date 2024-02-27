
#ifndef SRC_WRAPPERS_MERIC_W_MERIC_H_
#define SRC_WRAPPERS_MERIC_W_MERIC_H_

namespace espreso {

struct MERICWrapperData;

struct MERICWrapper {

public:
    void init();
    void start(const char* region);
    void end(const char* region);
    void finish();

protected:
    MERICWrapperData *_data;
};

}

#endif /* SRC_WRAPPERS_MERIC_W_MERIC_H_ */
