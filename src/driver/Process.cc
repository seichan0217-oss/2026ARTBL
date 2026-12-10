#include "Driver.h"
#include <cerrno>
#include <cstring>
#include <fcntl.h>
#include <iomanip>
#include <iostream>
#include <regex>
#include <sys/wait.h>
#include <unistd.h>
namespace artbl::cli {
    std::string runId(int run) {
        std::ostringstream out;
        out<<std::setfill('0')<<std::setw(6)<<run;
        return out.str();
    }
    std::string quote(const std::string& value) {
        static const std::regex safe("[A-Za-z0-9_@%+=:,./-]+");
        if(std::regex_match(value,safe))return value;
        std::string result="'";
        for(char c:value)result+=c=='\''?"'\"'\"'":std::string(1,c);
        return result+"'";
    }
    std::string commandText(const Words& values) {
        std::string result;
        for(const auto& value:values) {
            if(!result.empty())result+=' ';
            result+=quote(value);
        }
        return result;
    }
    void requireFile(const fs::path& path) {
        ensure(fs::is_regular_file(path)&&access(path.c_str(),R_OK)==0,"Input not readable: "+path.string());
    }
    InputFiles inputFiles(const fs::path& directory,const std::string& rid,bool requireAmaneq) {
        InputFiles result;
        result.amaneq=directory/("run"+rid+".root");
        if(requireAmaneq)requireFile(result.amaneq);
        else if(!fs::is_regular_file(result.amaneq))result.amaneq.clear();
        const auto standard=directory/("rayraw_run"+rid+".tree.root");
        std::vector<std::pair<int,fs::path>> numbered;
        if(fs::is_directory(directory))for(const auto& entry:fs::directory_iterator(directory)) {
            std::smatch match;
            const auto name=entry.path().filename().string();
            if(std::regex_match(name,match,std::regex("rayraw([0-9]+)_run"+rid+"\\.tree\\.root"))) {
                requireFile(entry.path());
                numbered.emplace_back(std::stoi(match[1]),entry.path());
            }
        }
        std::sort(numbered.begin(),numbered.end());
        for(const auto& item:numbered)result.streams.push_back(item.second);
        if(fs::is_regular_file(standard)) {
            requireFile(standard);
            bool alias=false;
            for(const auto& path:result.streams)if(fs::equivalent(path,standard))alias=true;
            if(!alias)result.streams.insert(result.streams.begin(),standard);
        }
        ensure(!result.streams.empty(),"No RAYRAW tree for run "+rid+" in "+directory.string());
        result.standard=fs::is_regular_file(standard)?standard:result.streams.front();
        return result;
    }
    void runtimeEnvironment(const fs::path& project) {
        fs::path root;
        if(const auto* value=getenv("ARTBL_ROOT"))root=resolved(value);
        else {
            std::ifstream cache(project/"build/CMakeCache.txt");
            std::string line;
            while(std::getline(cache,line))if(line.rfind("ROOT_DIR:",0)==0) {
                const auto equal=line.find('=');
                if(equal!=std::string::npos)root=fs::path(line.substr(equal+1)).parent_path();
            }
            if(root.empty())root=ARTBL_ROOT_DEFAULT;
        }
        ensure(fs::is_regular_file(root/"lib/libCore.so"),"ROOT library directory not found under "+root.string()+"; set ARTBL_ROOT");
        setenv("ROOTSYS",root.c_str(),1);
        std::string library=(root/"lib").string();
        if(const auto* old=getenv("LD_LIBRARY_PATH"))if(*old)library+=":"+std::string(old);
        setenv("LD_LIBRARY_PATH",library.c_str(),1);
    }
    int launch(const Words& command,const fs::path& log) {
        ensure(!command.empty(),"Empty command");
        std::vector<char*> argv;
        for(const auto& value:command)argv.push_back(const_cast<char*>(value.c_str()));
        argv.push_back(nullptr);
        const auto pid=fork();
        ensure(pid>=0,"fork failed: "+std::string(std::strerror(errno)));
        if(pid==0) {
            if(!log.empty()) {
                int fd=open(log.c_str(),O_WRONLY|O_APPEND);
                if(fd<0||dup2(fd,STDOUT_FILENO)<0||dup2(fd,STDERR_FILENO)<0)_exit(126);
                if(fd>STDERR_FILENO)close(fd);
            }
            execv(argv[0],argv.data());
            std::cerr<<"Cannot execute "<<command[0]<<": "<<std::strerror(errno)<<'\n';
            _exit(127);
        }
        int status=0;
        while(waitpid(pid,&status,0)<0)ensure(errno==EINTR,"waitpid failed");
        return WIFEXITED(status)?WEXITSTATUS(status):128+WTERMSIG(status);
    }
}
