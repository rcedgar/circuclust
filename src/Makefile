BINDIR := ../bin
OBJDIR := o
BINPATH := $(BINDIR)/circuclust

CPPFLAGS := $(CPPFLAGS) -DNDEBUG -pthread

CXX = g++
CXXFLAGS := $(CXXFLAGS) -O3 -fopenmp -ffast-math -msse -mfpmath=sse

UNAME_S := $(shell uname -s)
LDFLAGS := $(LDFLAGS) -O3 -fopenmp -pthread -lpthread
ifeq ($(UNAME_S),Linux)
    LDFLAGS += -static
endif

HDRS = \
  alndata.h \
  bandalign.h \
  alpha.h \
  cmds.h \
  countsort.h \
  fastaseqsource.h \
  fastq.h \
  fastqseqsource.h \
  fileseqsource.h \
  filetype.h \
  gobuff.h \
  kmerindex.h \
  linereader.h \
  lockobj.h \
  lockobjs.h \
  mx.h \
  myopts.h \
  myutils.h \
  obj.h \
  objmgr.h \
  objtype.h \
  objtypes.h \
  omplock.h \
  partition.h \
  pathinfo.h \
  seq.h \
  seqdb.h \
  seqinfo.h \
  seqsource.h \
  sfasta.h \
  sort.h \
  tracebit.h \
  translator.h \
  xdpmem.h \

OBJS = \
  $(OBJDIR)/align.o \
  $(OBJDIR)/alignpair.o \
  $(OBJDIR)/alndata.o \
  $(OBJDIR)/alpha.o \
  $(OBJDIR)/bandalign.o \
  $(OBJDIR)/cluster.o \
  $(OBJDIR)/codes.o \
  $(OBJDIR)/fastaseqsource.o \
  $(OBJDIR)/fastq.o \
  $(OBJDIR)/fastqseqsource.o \
  $(OBJDIR)/fileseqsource.o \
  $(OBJDIR)/kmerindex.o \
  $(OBJDIR)/filetype.o \
  $(OBJDIR)/linereader.o \
  $(OBJDIR)/lockobj.o \
  $(OBJDIR)/mx.o \
  $(OBJDIR)/objmgr.o \
  $(OBJDIR)/circuclust_main.o \
  $(OBJDIR)/myutils.o \
  $(OBJDIR)/overhangs.o \
  $(OBJDIR)/partition.o \
  $(OBJDIR)/pathinfo.o \
  $(OBJDIR)/revcompseq.o \
  $(OBJDIR)/rotate.o \
  $(OBJDIR)/rotatelongorf.o \
  $(OBJDIR)/search.o \
  $(OBJDIR)/seqdb.o \
  $(OBJDIR)/seqdbfromfasta.o \
  $(OBJDIR)/seqinfo.o \
  $(OBJDIR)/seqsource.o \
  $(OBJDIR)/sfasta.o \
  $(OBJDIR)/substmx.o \
  $(OBJDIR)/tracebackbitmem.o \
  $(OBJDIR)/translator.o \
  $(OBJDIR)/usort.o \
  $(OBJDIR)/viterbifastmem.o \
  $(OBJDIR)/writealn.o \

.PHONY: clean FORCE

$(BINPATH) : $(BINDIR)/ $(OBJDIR)/ $(OBJS)
	$(CXX) $(LDFLAGS) $(OBJS) -o $(BINPATH)
	strip -d $(BINPATH)

$(OBJDIR)/ :
	mkdir -p $(OBJDIR)/

$(BINDIR)/ :
	mkdir -p $(BINDIR)/

# Version string: short commit hash, -dirty if tracked files in src/ have
# uncommitted changes, and commit date. Checked on every make; the header is
# rewritten only if it changes. Empty if not in a git repository, then the
# version shows the platform instead.
$(OBJDIR)/gitver.h : FORCE | $(OBJDIR)/
	@if git ls-files --error-unmatch Makefile >/dev/null 2>&1 && \
	  v=`git log -1 --abbrev=7 --date=format:'%Y-%m-%d %H:%M' --format='%h@ %cd'` ; then \
		if git diff --quiet HEAD -- . ; then d= ; else d=-dirty ; fi ; \
		echo "#define GIT_VERSION \"$$v\"" | sed "s/@/$$d/" ; \
	else \
		echo "/* no git version */" ; \
	fi > $@.tmp
	@if cmp -s $@.tmp $@ ; then rm -f $@.tmp ; else mv $@.tmp $@ ; fi

FORCE :

$(OBJDIR)/myutils.o : $(OBJDIR)/gitver.h
$(OBJDIR)/myutils.o : CPPFLAGS += -DHAVE_GITVER -I$(OBJDIR)

$(OBJDIR)/%.o : %.cpp $(HDRS)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -c -o $@ $<

clean:
	rm -rf $(OBJDIR)/ $(BINPATH)
