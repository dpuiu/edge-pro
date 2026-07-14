#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <map>
#include <algorithm>
#include <cstdlib>
#include <climits>
#include <cstdio>
#include <stdint.h>  // for uintX_t
#include <omp.h>
#include <sysexits.h>

using namespace std;

#define READ_WEIGHT 2520  // LCM(1..10)
#ifndef MAX_THREADS
#define MAX_THREADS 16    // for safety
#endif
#define MIN_LINES_PER_WORK_UNIT 50000

typedef vector<string> WorkUnit;
typedef struct {
  string reference;
  bool paired_end;
  bool concordant;
  bool unmapped;
  bool unmapped_mate;
  bool first_mate;
  bool second_mate;
  unsigned int left_pos;
  int score;
} AlignmentInfo;

typedef struct {
  AlignmentInfo first;
  AlignmentInfo second;
} MatePairAlignmentInfo;

void worker_thread();
void report_per_base_coverage();
bool valid_work_unit(WorkUnit &w);
WorkUnit get_work();
void do_work(WorkUnit &w);
void process_read_alignments(vector<string> &w);
void process_read_alignments(vector<AlignmentInfo> &alignments, int alignment_count);
AlignmentInfo parse_alignment_line(string &line);
unsigned int get_read_length(string filename);
void get_genome_sizes(string filename);
vector<vector<string> > break_up_work_unit(WorkUnit &w);
void process_concordant_alignments(vector<AlignmentInfo> &alignments);
void remove_discordant_pairs(vector<AlignmentInfo> &alignments);

static ifstream bowtie_input;

static map<string, int> genome_ids;
static map<string, uint32_t> genome_sizes;
static uint64_t uniq_read_count = 0;
static uint64_t mult_read_count = 0;
static map<string, vector<uint64_t> > uniq_coverage_starts;
static map<string, vector<uint64_t> > uniq_coverage_stops;
static map<string, vector<uint64_t> > mult_coverage_starts;
static map<string, vector<uint64_t> > mult_coverage_stops;
static uint64_t reads_processed = 0;

static string prefix;
static unsigned int read_length;

int main(int argc, char **argv) {
  string bowtie_filename, read_length_filename, genome_size_filename;

  if (argc != 5) {
    cerr << "Usage: count <bowtie file> <prefix> <read length> <genome size>" << endl;
    exit(EX_USAGE);
  }
  bowtie_filename = argv[1];
  prefix = argv[2];
  read_length_filename = argv[3];
  genome_size_filename = argv[4];

  #ifdef _OPENMP
  if (omp_get_max_threads() > MAX_THREADS)
    omp_set_num_threads(MAX_THREADS);
  cerr << "Using " << omp_get_max_threads() << " threads." << endl;
  #endif

  read_length = get_read_length(read_length_filename);
  get_genome_sizes(genome_size_filename);

  bowtie_input.open(bowtie_filename.c_str());

  map<string, int>::iterator it;
  for (it = genome_ids.begin(); it != genome_ids.end(); it++) {
    string genome_name = it->first;
    uint32_t genome_size = genome_sizes[genome_name];
    uniq_coverage_starts[genome_name].resize(genome_size + 1, 0);
    uniq_coverage_stops[genome_name].resize(genome_size + 1, 0);
    mult_coverage_starts[genome_name].resize(genome_size + 1, 0);
    mult_coverage_stops[genome_name].resize(genome_size + 1, 0);
  }

  #pragma omp parallel
  {
    worker_thread();
  }

  report_per_base_coverage();

  return 0;
}

void worker_thread() {
  WorkUnit work;
  
  while (valid_work_unit(work = get_work()))
    do_work(work);
}

void report_per_base_coverage() {
  ofstream reads;

  reads.open((prefix + ".numberReads").c_str());
  reads << uniq_read_count + mult_read_count << endl;
  reads.close();

  reads.open((prefix + ".numberUniqueReads").c_str());
  reads << uniq_read_count << endl;
  reads.close();

  reads.open((prefix + ".numberMultiReads").c_str());
  reads << mult_read_count << endl;
  reads.close();

  map<string, int>::iterator it;
  for (it = genome_ids.begin(); it != genome_ids.end(); it++) {
    string genome_name = it->first;
    int genome_id = it->second;
    
    uint64_t uniq_coverage = 0;
    uint64_t mult_coverage = 0;
    stringstream ss;
    ss << "_" << genome_id;
    string suffix = ss.str();
    ofstream uout((prefix + ".uniqueCounts" + suffix).c_str());
    ofstream mout((prefix + ".multipleCounts" + suffix).c_str());

    for (int i = 1; i <= read_length; i++) {
      uniq_coverage += uniq_coverage_stops[genome_name][i];
      mult_coverage += mult_coverage_stops[genome_name][i];
    }
    for (int i = 1; i <= genome_sizes[genome_name]; i++) {
      uniq_coverage += uniq_coverage_starts[genome_name][i];
      mult_coverage += mult_coverage_starts[genome_name][i];
      uniq_coverage -= uniq_coverage_stops[genome_name][i];
      mult_coverage -= mult_coverage_stops[genome_name][i];
      // Perhaps we should standardize the output format?
      uout << i << "\t" << uniq_coverage / READ_WEIGHT << endl;
      mout << i << "\t" << mult_coverage * 1.0 / READ_WEIGHT << endl;
    }

    uout.close();
    mout.close();
  }


}

bool valid_work_unit(WorkUnit &w) {
  return ! w.empty();
}

// Read from file all alignments from same read, and return them all
WorkUnit get_work() {
  static string last_line = "";  // Buffer needed to allow "unreading"
  static string last_id = "";
  static bool no_more_work = false;
  int lines_read_this_time = 0;
  vector<string> alignments;

  // All I/O must be in a critical section
  // Because we maintain a buffer (last_line), the entire function
  // is effectively I/O, so it's all in a critical section
  #pragma omp critical(get_work)
  {
    string line, read_id;

    if (last_line.compare("") != 0) {
      alignments.push_back(last_line);
      last_line = "";
    }

    // "Infinite" loop, only exits via break, only enters if work to do
    // if (! no_more_work) + while (true)
    while (! no_more_work) {
      getline(bowtie_input, line);
      if (bowtie_input.eof()) {
        no_more_work = true;
        break;
      }
      if (line[0] == '@')
        continue;
      if (++lines_read_this_time < MIN_LINES_PER_WORK_UNIT) {
        alignments.push_back(line);
        continue;
      }
      if (lines_read_this_time == MIN_LINES_PER_WORK_UNIT) {
        size_t first_tab_pos = alignments.back().find('\t');
        if (first_tab_pos == string::npos)
          continue;
        last_id = alignments.back().substr(0, first_tab_pos);
      }

      size_t first_tab_pos = line.find('\t');
      if (first_tab_pos == string::npos)
        continue;
      read_id = line.substr(0, first_tab_pos);

      if (last_id.compare("") == 0) {
        last_id = read_id;
        alignments.push_back(line);
      }
      else if (last_id.compare(read_id) == 0) {
        alignments.push_back(line);
      }
      else {
        last_line = line;
        last_id = read_id;
        break;
      }
    }  // while
  } // critical section

  return alignments;
}

void do_work(WorkUnit &w) {
  vector<vector<string> > broken_up_unit = break_up_work_unit(w);
  for (int i = 0; i < broken_up_unit.size(); i++) {
    process_read_alignments(broken_up_unit[i]);
    #pragma omp critical(report)
    {
      reads_processed++;
      if (reads_processed % 1000000 == 0)
        cerr << "Processed read " << reads_processed << endl;
    }
  }
}

void process_read_alignments(vector<AlignmentInfo> &alignments, int alignment_count=-1) {
  if (alignments.empty())
    return;

  // For multi-mapped reads, consider only "good" alignments
  if (alignments.size() != 1 && alignment_count < 0) {
    int max_score = alignments[0].score;
    for (int i = 1; i < alignments.size(); i++)
      if (max_score < alignments[i].score)
        max_score = alignments[i].score;
    int threshold = (int) min(max_score * 1.15, max_score - 3.0);

    vector<AlignmentInfo> qualifiers;
    for (int i = 0; i < alignments.size(); i++)
      if (alignments[i].score >= threshold)
        qualifiers.push_back(alignments[i]);
    alignments = qualifiers;
  }
  if (alignment_count < 0)
    alignment_count = alignments.size();

  map<string, vector<uint64_t> > *coverage_starts, *coverage_stops;

  if (alignment_count == 1) {
    #pragma omp atomic
    uniq_read_count++;

    coverage_starts = &uniq_coverage_starts;
    coverage_stops = &uniq_coverage_stops;
  }
  else {
    #pragma omp atomic
    mult_read_count++;

    coverage_starts = &mult_coverage_starts;
    coverage_stops = &mult_coverage_stops;
  }

  int read_weight = READ_WEIGHT / alignment_count;
  for (int i = 0; i < alignments.size(); i++) {
    string genome_name = alignments[i].reference.c_str();
    int start = alignments[i].left_pos;
    int stop = start + read_length;
    uint32_t genome_size = genome_sizes[genome_name];
    if (stop > genome_size)
      stop -= genome_size;

    #pragma omp atomic
    (*coverage_starts)[genome_name][start] += read_weight;

    #pragma omp atomic
    (*coverage_stops)[genome_name][stop] += read_weight;
  }
}

void process_concordant_alignments(vector<AlignmentInfo> &alignments) {
  vector<MatePairAlignmentInfo> pairs;
  for (int i = 0; i < alignments.size(); i += 2) {
    MatePairAlignmentInfo pair = { alignments[i], alignments[i+1] };
    pairs.push_back(pair);
  }

  if (pairs.size() != 1) {
    int max_score = pairs[0].first.score;
    for (int i = 1; i < pairs.size(); i++)
      if (max_score < pairs[i].first.score)
        max_score = pairs[i].first.score;
    int threshold = (int) min(max_score * 1.15, max_score - 3.0);

    vector<MatePairAlignmentInfo> qualifiers;
    for (int i = 0; i < pairs.size(); i++)
      if (pairs[i].first.score >= threshold)
        qualifiers.push_back(pairs[i]);
    pairs = qualifiers;
  }

  if (pairs.size() != 1) {
    int max_score = pairs[0].second.score;
    for (int i = 1; i < pairs.size(); i++)
      if (max_score < pairs[i].second.score)
        max_score = pairs[i].second.score;
    int threshold = (int) min(max_score * 1.15, max_score - 3.0);

    vector<MatePairAlignmentInfo> qualifiers;
    for (int i = 0; i < pairs.size(); i++)
      if (pairs[i].second.score >= threshold)
        qualifiers.push_back(pairs[i]);
    pairs = qualifiers;
  }

  alignments.clear();
  for (int i = 0; i < pairs.size(); i++) {
    alignments.push_back(pairs[i].first);
    alignments.push_back(pairs[i].second);
  }
  process_read_alignments(alignments, pairs.size());
}

// Handle all alignments for a given read (or read pair)
void process_read_alignments(vector<string> &w) {
  vector<string>::iterator it;
  vector<AlignmentInfo> alignments;

  // Parse each line and find max. score
  for (it = w.begin(); it < w.end(); it++) {
    AlignmentInfo info = parse_alignment_line(*it);
    alignments.push_back( info );
  }

  // no real alignments
  if (alignments[0].unmapped)
    return;

  if (alignments[0].paired_end) {
    if (alignments[0].concordant) {
      process_concordant_alignments(alignments);
      return;
    }
    remove_discordant_pairs(alignments);

    vector<AlignmentInfo> first_read_alignments, second_read_alignments;
    for (int i = 0; i < alignments.size(); i++)
      if (alignments[i].first_mate)
        first_read_alignments.push_back(alignments[i]);
      else
        second_read_alignments.push_back(alignments[i]);

    process_read_alignments(first_read_alignments);
    process_read_alignments(second_read_alignments);
    return;
  }
  process_read_alignments(alignments);
}

AlignmentInfo parse_alignment_line(string &line) {
  AlignmentInfo info;
  size_t tab_pos = 0;
  int field_num = 1;  // 1-based, according to fields in SAM spec.
  bool in_optional_fields = false;
  int flag;
  size_t next_tab;
  string full_reference;

  info.unmapped = true;

  while (true) {
    tab_pos = line.find('\t', tab_pos);
    if (tab_pos == string::npos)
      break;
    tab_pos++;
    field_num++;
    if (! in_optional_fields) {
      switch (field_num) {
        case 2 :  // FLAG
          flag = atoi(line.substr(tab_pos).c_str());
          info.paired_end = flag & 0x01;
          info.concordant = flag & 0x02;
          info.unmapped = flag & 0x04;
          info.unmapped_mate = flag & 0x08;
          info.first_mate = flag & 0x40;
          info.second_mate = flag & 0x80;
          break;
        case 3 :  // RNAME
          next_tab = line.find('\t', tab_pos);
          full_reference = line.substr(tab_pos, next_tab - tab_pos);
          // Questionable code - should we really only focus on this part of id?
          next_tab = full_reference.find_last_of('|');
          full_reference[next_tab] = '\0';
          info.reference = full_reference.substr(full_reference.find_last_of('|') + 1);
          break;
        case 4 :  // POS
          info.left_pos = atoi(line.substr(tab_pos).c_str());
          break;
        case 12 : // AS, etc.
          in_optional_fields = true;
          break;
      }
    }

    if (in_optional_fields) {
      if (line.substr(tab_pos, 5).compare("AS:i:") == 0) {
        info.score = atoi(line.substr(tab_pos + 5).c_str());
      }
    }
  }

  return info;
}

unsigned int get_read_length(string filename) {
  ifstream ifs(filename.c_str());
  unsigned int ui;

  ifs >> ui;
  ifs.close();
  return ui;
}

void get_genome_sizes(string filename) {
  ifstream ifs(filename.c_str());
  char buf[BUFSIZ], str[BUFSIZ];
  string real_str;
  uint32_t size;
  int id = 0;

  while (true) {
    ifs.getline(buf, BUFSIZ);
    if (ifs.eof())
      break;
    sscanf(buf, "%s %u", str, &size);
    real_str = str;
    genome_sizes[real_str] = size;
    genome_ids[real_str] = id++;
  }

  ifs.close();
}

vector<vector<string> > break_up_work_unit(WorkUnit &w) {
  map<string, vector<string> > alignment_groups;
  vector<vector<string> > broken_up_unit;

  for (int i = 0; i < w.size(); i++) {
    if (w[i][0] == '@')
      continue;

    size_t first_tab_pos = w[i].find('\t');
    if (first_tab_pos == string::npos)
      continue;
    string read_id = w[i].substr(0, first_tab_pos);
    alignment_groups[read_id].push_back(w[i]);
  }
  map<string, vector<string> >::iterator it = alignment_groups.begin();
  while (it != alignment_groups.end()) {
    broken_up_unit.push_back(it->second);
    it++;
  }
  return broken_up_unit;
}

void remove_discordant_pairs(vector<AlignmentInfo> &alignments) {
  vector<AlignmentInfo>::iterator it = alignments.begin();
  while (it < alignments.end()) {
    if (! it->unmapped_mate) {
      it = alignments.erase(it);
    }
    else {
      it++;
    }
  }
}
