#include "PhMattSubmissionTests.hh"

#include <stdexcept>

void submissionTest(const SimFlags& flags, const std::string& submitFile)
{
    if (flags.runMode == "naf")
    {
        const int submitCpus = GetRequestCpusFromSubmitFile(submitFile);
        if (submitCpus != -1 && submitCpus != flags.numThreadsNAF)
            throw std::runtime_error("request_cpus in job.submit must match numThreadsNAF.");
    }
    if (flags.shaperInfo && flags.numEvents != 1)
        throw std::runtime_error("Set numEvents = 1 when shaperInfo is enabled.");
}
