// Algorytm TRD (Target-Reaction Decomposition) do wyznaczania minimalnych zbiorów
// prekursorów w sieciach metabolicznych wczytywanych z plików .pnt (sieci Petriego).
// ?ród?o: Acuña, Milreu i in., Bioinformatics 28(19), 2012, 2474-2483.
//
// U?ycie:  program plik.pnt cel1 [cel2 ...] [--require t1,t2] [--forbid t3,t4]
//          cel = id miejsca (np. p12) albo jego nazwa z pliku (np. Place12).
//          --require (-r): MPS ma umo?liwia? wykonanie podanych tranzycji
//          --forbid  (-f): MPS ma powstawa? bez podanych tranzycji
//          Bez celu program zapyta o niego. Pomoc: program --help
//
// Podzia? pliku:
//   CZ??? 1: loader kolegi (bez zmian logiki)
//   CZ??? 2: algorithm TRD, przygotowanie sieci, operacje na zbiorach,
//            wykrywanie zbiorów opartych na cyklu bez startu (NOWE)
//   CZ??? 3: ??cznik z loaderem (buildNetwork) i main

#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <set>
#include <map>
#include <unordered_map>
#include <algorithm>
#include <cctype>
#include <iterator>
#include <random>
#include <stdexcept>

using namespace std;

// ===========================================================================
// CZ??? 1: LOADER SIECI (kod kolegi, logika bez zmian)
// ===========================================================================

struct Reaction {
    std::string rid;
    std::string name;
    std::set<std::string> substrates;
    std::set<std::string> products;
    std::map<std::string, int> sub_weights;
    std::map<std::string, int> prod_weights;
};

class MetabolicNetworkData {
public:
    std::map<std::string, std::string> places;
    std::map<std::string, std::string> name_to_pid;
    std::map<std::string, Reaction> reactions;

    std::set<std::string> sources;
    std::set<std::string> source_transitions;
    std::map<std::string, std::vector<std::string>> producers_of;
    std::map<std::string, std::vector<std::string>> consumers_of;

    static std::string trim(const std::string& str) {
        size_t first = str.find_first_not_of(" \t\r\n");
        if (first == std::string::npos) return "";
        size_t last = str.find_last_not_of(" \t\r\n");
        return str.substr(first, (last - first + 1));
    }

    static bool is_digits(const std::string& s) {
        if (s.empty()) return false;
        for (size_t i = 0; i < s.size(); ++i) {
            if (!std::isdigit(static_cast<unsigned char>(s[i]))) return false;
        }
        return true;
    }

    void add_place(const std::string& pid, const std::string& name = "") {
        std::string clean_name = trim(name.empty() ? pid : name);
        places[pid] = clean_name;
        name_to_pid[clean_name] = pid;
        if (producers_of.find(pid) == producers_of.end()) {
            producers_of[pid] = std::vector<std::string>();
        }
        if (consumers_of.find(pid) == consumers_of.end()) {
            consumers_of[pid] = std::vector<std::string>();
        }
    }

    void add_reaction(const std::string& rid,
        const std::set<std::string>& subs,
        const std::set<std::string>& prods,
        const std::string& name = "",
        const std::map<std::string, int>& sub_w = std::map<std::string, int>(),
        const std::map<std::string, int>& prod_w = std::map<std::string, int>()) {
        for (std::set<std::string>::const_iterator it = subs.begin(); it != subs.end(); ++it) {
            if (places.find(*it) == places.end()) add_place(*it);
        }
        for (std::set<std::string>::const_iterator it = prods.begin(); it != prods.end(); ++it) {
            if (places.find(*it) == places.end()) add_place(*it);
        }

        Reaction r;
        r.rid = rid;
        r.name = trim(name.empty() ? rid : name);
        r.substrates = subs;
        r.products = prods;

        for (std::set<std::string>::const_iterator it = subs.begin(); it != subs.end(); ++it) {
            std::map<std::string, int>::const_iterator w_it = sub_w.find(*it);
            r.sub_weights[*it] = (w_it != sub_w.end()) ? w_it->second : 1;
        }
        for (std::set<std::string>::const_iterator it = prods.begin(); it != prods.end(); ++it) {
            std::map<std::string, int>::const_iterator w_it = prod_w.find(*it);
            r.prod_weights[*it] = (w_it != prod_w.end()) ? w_it->second : 1;
        }

        reactions[rid] = r;
    }

    void build_indices() {
        producers_of.clear();
        consumers_of.clear();
        source_transitions.clear();
        sources.clear();

        for (std::map<std::string, std::string>::const_iterator it = places.begin(); it != places.end(); ++it) {
            producers_of[it->first] = std::vector<std::string>();
            consumers_of[it->first] = std::vector<std::string>();
        }

        std::set<std::string> produced_by_regular;
        std::set<std::string> produced_by_source_trans;

        for (std::map<std::string, Reaction>::const_iterator it = reactions.begin(); it != reactions.end(); ++it) {
            const std::string& rid = it->first;
            const Reaction& r = it->second;

            for (std::set<std::string>::const_iterator s_it = r.substrates.begin(); s_it != r.substrates.end(); ++s_it) {
                consumers_of[*s_it].push_back(rid);
            }
            for (std::set<std::string>::const_iterator p_it = r.products.begin(); p_it != r.products.end(); ++p_it) {
                producers_of[*p_it].push_back(rid);
            }

            if (r.substrates.empty()) {
                source_transitions.insert(rid);
                produced_by_source_trans.insert(r.products.begin(), r.products.end());
            }
            else {
                produced_by_regular.insert(r.products.begin(), r.products.end());
            }
        }

        for (std::map<std::string, std::string>::const_iterator it = places.begin(); it != places.end(); ++it) {
            if (produced_by_regular.find(it->first) == produced_by_regular.end()) {
                sources.insert(it->first);
            }
        }
        sources.insert(produced_by_source_trans.begin(), produced_by_source_trans.end());
    }
};


// `context` (np. "miejsce p3") trafia tylko do ostrzezen wypisywanych na cerr, gdy
// token jest niepoprawny. Niepoprawny token jest pomijany (zmienia to topologie
// sieci), a niepoprawna waga zastepowana jest wartoscia 1 (wagi nie wplywaja na TRD).
std::vector<std::pair<std::string, int>> parse_pnt_tokens(const std::string& text_part,
    const std::string& context = "") {
    std::istringstream iss(text_part);
    std::vector<std::string> raw_tokens;
    std::string tok;
    while (iss >> tok) {
        raw_tokens.push_back(tok);
    }

    std::vector<std::pair<std::string, int>> result;
    for (size_t i = 0; i < raw_tokens.size(); ++i) {
        std::string t = raw_tokens[i];
        size_t colon = t.find(':');

        if (colon != std::string::npos) {
            std::string t_idx = t.substr(0, colon);
            std::string w_str = t.substr(colon + 1);
            if (w_str.empty() && i + 1 < raw_tokens.size()) {
                w_str = raw_tokens[++i];
            }
            if (MetabolicNetworkData::is_digits(t_idx) && MetabolicNetworkData::is_digits(w_str)) {
                result.push_back(std::make_pair("t" + t_idx, std::stoi(w_str)));
            }
            else {
                std::cerr << "Ostrzezenie (" << context << "): niepoprawny token '" << t
                    << "', luk pominiety\n";
            }
        }
        else if (MetabolicNetworkData::is_digits(t)) {
            if (i + 1 < raw_tokens.size() && raw_tokens[i + 1][0] == ':') {
                std::string w_str = raw_tokens[i + 1].substr(1);
                ++i;
                if (w_str.empty() && i + 1 < raw_tokens.size()) {
                    w_str = raw_tokens[++i];
                }
                int w = 1;
                if (MetabolicNetworkData::is_digits(w_str)) {
                    w = std::stoi(w_str);
                }
                else {
                    std::cerr << "Ostrzezenie (" << context << "): niepoprawna waga luku do t" << t
                        << ", przyjeto 1\n";
                }
                result.push_back(std::make_pair("t" + t, w));
            }
            else {
                result.push_back(std::make_pair("t" + t, 1));
            }
        }
        else {
            std::cerr << "Ostrzezenie (" << context << "): nierozpoznany token '" << t
                << "', pominiety\n";
        }
    }
    return result;
}

MetabolicNetworkData load_from_pnt(const std::string& filepath) {
    MetabolicNetworkData net;
    std::ifstream file(filepath.c_str());
    if (!file.is_open()) {
        throw std::runtime_error("Nie mozna otworzyc pliku: " + filepath);
    }

    int section = 0;
    std::map<std::string, std::set<std::string>> subs_map, prods_map;
    std::map<std::string, std::map<std::string, int>> sub_w, prod_w;
    std::map<std::string, std::string> trans_names;
    std::set<std::string> all_tids;

    std::string line;
    while (std::getline(file, line)) {
        std::string s = MetabolicNetworkData::trim(line);
        if (s.empty()) continue;

        if (s[0] == 'P' && s.find("PRE,POST") != std::string::npos) {
            section = 1;
            continue;
        }
        else if (s[0] == '@') {
            section++;
            continue;
        }
        else if (s.find("place nr.") == 0 || s.find("trans nr.") == 0) {
            continue;
        }

        if (section == 1) {
            std::string pre_str = s, post_str = "";
            size_t comma_pos = s.find(',');
            if (comma_pos != std::string::npos) {
                pre_str = s.substr(0, comma_pos);
                post_str = s.substr(comma_pos + 1);
            }

            std::istringstream iss(pre_str);
            std::string p_idx, marking;
            if (!(iss >> p_idx >> marking)) continue;
            if (!MetabolicNetworkData::is_digits(p_idx)) continue;

            std::string pid = "p" + p_idx;
            net.add_place(pid);

            std::string rest_pre;
            std::getline(iss, rest_pre);

            std::vector<std::pair<std::string, int>> pre_list = parse_pnt_tokens(rest_pre, "miejsce " + pid + ", PRE");
            for (size_t i = 0; i < pre_list.size(); ++i) {
                std::string tid = pre_list[i].first;
                int w = pre_list[i].second;
                prods_map[tid].insert(pid);
                prod_w[tid][pid] = w;
                all_tids.insert(tid);
            }

            std::vector<std::pair<std::string, int>> post_list = parse_pnt_tokens(post_str, "miejsce " + pid + ", POST");
            for (size_t i = 0; i < post_list.size(); ++i) {
                std::string tid = post_list[i].first;
                int w = post_list[i].second;
                subs_map[tid].insert(pid);
                sub_w[tid][pid] = w;
                all_tids.insert(tid);
            }
        }
        else if (section == 2 || section == 3) {
            size_t colon = s.find(':');
            if (colon != std::string::npos) {
                std::string idx_str = MetabolicNetworkData::trim(s.substr(0, colon));
                if (MetabolicNetworkData::is_digits(idx_str)) {
                    std::istringstream iss(s.substr(colon + 1));
                    std::string obj_name;
                    if (iss >> obj_name) {
                        if (section == 2) {
                            net.add_place("p" + idx_str, obj_name);
                        }
                        else {
                            std::string tid = "t" + idx_str;
                            trans_names[tid] = obj_name;
                            all_tids.insert(tid);
                        }
                    }
                }
            }
        }
    }

    for (std::set<std::string>::const_iterator it = all_tids.begin(); it != all_tids.end(); ++it) {
        std::string tid = *it;
        std::string t_name = trans_names.count(tid) ? trans_names[tid] : tid;
        net.add_reaction(tid, subs_map[tid], prods_map[tid], t_name, sub_w[tid], prod_w[tid]);
    }

    net.build_indices();
    return net;
}

MetabolicNetworkData load_network(const std::string& filepath) {
    size_t dot = filepath.find_last_of('.');
    std::string ext = (dot != std::string::npos) ? filepath.substr(dot) : "";
    std::transform(ext.begin(), ext.end(), ext.begin(), ::tolower);

    if (ext == ".pnt") {
        return load_from_pnt(filepath);
    }
    throw std::invalid_argument("Nieobslugiwany format pliku: " + ext);
}


// ===========================================================================
// CZ??? 2: ALGORYTM TRD
// ===========================================================================
//
// Jak program rozumie sie? Petriego z pliku .pnt:
//   miejsce            = metabolit (id z loadera, np. "p12"; nazwa w places[id])
//   tranzycja          = reakcja
//   ?uk miejsce->tranz = metabolit jest substratem reakcji
//   ?uk tranz->miejsce = metabolit jest produktem reakcji
// U?ywana jest wy??cznie topologia (które metabolity wchodz? i wychodz? z reakcji),
// tak jak w modelu z artyku?u (Sekcja 1). Ignorowane s?: wagi ?uków
// (sub_weights / prod_weights), znakowanie pocz?tkowe, pojemno?ci i czasy.
// Nie ma te? semantyki ?etonów: metabolit u?yty przez reakcj? nie jest
// "zu?ywany", a ?ród?a s? dost?pne w nieograniczonej ilo?ci.
// Tranzycje bez miejsc wej?ciowych (dop?yw z zewn?trz) i bez miejsc wyj?ciowych
// (odp?yw) s? pomijane przez buildNetwork: ich rola, czyli oznaczenie ?róde?,
// jest ju? zapisana w zbiorze sources z loadera.
//
// Struktura Reaction jest wspólna z loaderem (rid, substrates, products...).

using Metabolite = string;
using MetaboliteSet = set<Metabolite>;
using SetCollection = vector<MetaboliteSet>;

struct Network {
    vector<Reaction> reactions;          // indeks w wektorze = id reakcji dla TRD

    MetaboliteSet externalMetabolites;   // zbiór ?róde? S (z loadera: sources)
    MetaboliteSet targets;               // zbiór celów T

    // producers[m] = indeksy reakcji r takich, ?e m ? Prod(r).
    // Budowane w buildNetwork(), wi?c findProducingReactions mo?e po prostu
    // czyta? z tej mapy.
    map<Metabolite, vector<int>> producers;
};


// ---------------------------------------------------------------------------
// Operacje na zbiorach i kolekcjach zbiorów
// ---------------------------------------------------------------------------
//
// Uwaga: pusta kolekcja {} oznacza "brak rozwi?za?", a kolekcja {?}
// (jeden pusty zbiór) oznacza "jedno rozwi?zanie: nic nie trzeba dostarcza?".
// To dwie ró?ne rzeczy i wszystkie funkcje poni?ej traktuj? je inaczej.

// Suma dwóch zbiorów: A ? B.
MetaboliteSet setUnion(
    const MetaboliteSet& A,
    const MetaboliteSet& B
) {
    MetaboliteSet result;
    std::set_union(A.begin(), A.end(), B.begin(), B.end(),
        std::inserter(result, result.end()));
    return result;
}

// Ró?nica dwóch zbiorów: A \ B (elementy A, których nie ma w B).
MetaboliteSet setDifference(
    const MetaboliteSet& A,
    const MetaboliteSet& B
) {
    MetaboliteSet result;
    std::set_difference(A.begin(), A.end(), B.begin(), B.end(),
        std::inserter(result, result.end()));
    return result;
}

// Sprawdzenie, czy A zawiera si? w B: A ? B.
bool isSubset(
    const MetaboliteSet& A,
    const MetaboliteSet& B
) {
    return std::includes(B.begin(), B.end(), A.begin(), A.end());
}

// Porównanie pomocnicze dla minimalize: najpierw rosn?co po liczno?ci,
// przy równej liczno?ci leksykograficznie (?eby wynik by? deterministyczny).
static bool smallerFirst(const MetaboliteSet& a, const MetaboliteSet& b) {
    if (a.size() != b.size()) return a.size() < b.size();
    return a < b;
}

// Usuwanie zbiorów nieminimalnych: zostaj? tylko te zbiory kolekcji,
// które nie s? nadzbiorem ?adnego innego jej zbioru. Duplikaty te? znikaj?
// (zostaje jeden egzemplarz).
SetCollection minimalize(
    const SetCollection& collection
) {
    SetCollection sorted = collection;
    std::sort(sorted.begin(), sorted.end(), smallerFirst);

    SetCollection result;
    for (size_t i = 0; i < sorted.size(); ++i) {
        bool dominated = false;
        for (size_t j = 0; j < result.size(); ++j) {
            if (isSubset(result[j], sorted[i])) {
                dominated = true;
                break;
            }
        }
        if (!dominated) result.push_back(sorted[i]);
    }
    return result;
}

// ??czenie dwóch kolekcji zbiorów:
//   crossUnions(A, B) = minimalne spo?ród { a ? b : a ? A, b ? B }.
//  - Je?li A lub B jest puste ({} = brak rozwi?za?), wynik jest pusty.
//  - Element neutralny to {?}: crossUnions(A, {?}) = minimalize(A).
SetCollection crossUnions(
    const SetCollection& A,
    const SetCollection& B
) {
    SetCollection result;
    for (size_t i = 0; i < A.size(); ++i) {
        for (size_t j = 0; j < B.size(); ++j) {
            result.push_back(setUnion(A[i], B[j]));
        }
    }
    return minimalize(result);
}


// ---------------------------------------------------------------------------
// Operacje na sieci
// ---------------------------------------------------------------------------

// Odbudowuje indeks network.producers (metabolit -> reakcje, które go produkuj?)
// na podstawie network.reactions. Wywo?a? po ka?dej zmianie listy reakcji.
void buildProducersIndex(Network& network) {
    network.producers.clear();
    for (size_t i = 0; i < network.reactions.size(); ++i) {
        const MetaboliteSet& products = network.reactions[i].products;
        for (MetaboliteSet::const_iterator p = products.begin(); p != products.end(); ++p) {
            network.producers[*p].push_back(static_cast<int>(i));
        }
    }
}

// Znajdowanie reakcji produkuj?cych dany metabolit.
// Zwraca indeksy reakcji r (w network.reactions) takich, ?e metabolite ? Prod(r),
// w kolejno?ci rosn?cej. Dla metabolitu, którego nikt nie produkuje (np. ?ród?o)
// albo którego w ogóle nie ma w sieci, zwraca pusty wektor.
// Zwraca referencj? do indeksu (bez kopiowania wektora). Jest wa?na do nast?pnej
// zmiany network.producers, wi?c wo?aj?cy nie powinien jej trzyma? po
// buildProducersIndex.
const vector<int>& findProducingReactions(
    const Network& network,
    const Metabolite& metabolite
) {
    static const vector<int> none;
    map<Metabolite, vector<int> >::const_iterator it = network.producers.find(metabolite);
    return it == network.producers.end() ? none : it->second;
}

// Sprawdzanie minimalno?ci zbioru brakuj?cych substratów reakcji (Lemat 10).
//
// "Brakuj?ce substraty" reakcji r przy dost?pnym zbiorze A to Subs(r) \ A.
// Reakcja r produkuj?ca metabolit `metabolite` jest minimalna, gdy ?adna inna
// reakcja produkuj?ca TEN SAM metabolit nie ma brakuj?cych substratów b?d?cych
// jej w?a?ciwym podzbiorem.
//
// Remisy: gdy dwie reakcje maj? identyczne zbiory braków, zostaje ta o mniejszym
// indeksie, wi?c z grupy równych dok?adnie jedna jest minimalna.
//
// Warunek wst?pny: reaction reactionId produkuje metabolite, w przeciwnym
// razie rzuca std::invalid_argument. Z?y reactionId rzuca std::out_of_range.
bool isReactionMinimal(
    const Network& network,
    int reactionId,
    const Metabolite& metabolite,
    const MetaboliteSet& available
) {
    const Reaction& r = network.reactions.at(reactionId);
    if (r.products.count(metabolite) == 0) {
        throw std::invalid_argument("Reakcja " + r.rid + " nie produkuje " + metabolite);
    }

    const vector<int>& competitors = findProducingReactions(network, metabolite);
    if (competitors.size() < 2) return true;   // jedyny producent, nie ma konkurencji

    const MetaboliteSet missing = setDifference(r.substrates, available);

    for (size_t i = 0; i < competitors.size(); ++i) {
        const int other = competitors[i];
        if (other == reactionId) continue;

        const MetaboliteSet otherMissing =
            setDifference(network.reactions[other].substrates, available);

        // other ma ?ci?le mniej braków (w?a?ciwy podzbiór) -> reactionId odpada
        if (otherMissing.size() < missing.size() && isSubset(otherMissing, missing)) {
            return false;
        }
        // remis: te same braki, wygrywa reakcja o mniejszym indeksie
        if (otherMissing == missing && other < reactionId) {
            return false;
        }
    }
    return true;
}


// ---------------------------------------------------------------------------
// Fabryki (Sekcja 2.3, Twierdzenie 2)
// ---------------------------------------------------------------------------
//
// Zbiór reakcji F jest fabryk? z X do T, gdy T ? Subs(F) ? X ? Prod(F).

// Maksymalna fabryka Fmax dla zbioru X (patrz dowód Twierdzenia 2).
// Reakcje usuwane s? kolejk?: reakcja odpada, gdy który? jej substrat nie jest
// w X ani nie ma ju? producenta w F.
//
// `candidates` zaw??a rozwa?ane reakcje do podanych indeksów.
// Zwraca indeksy reakcji z Fmax w kolejno?ci jak w `candidates`.
// Uwaga: fabryka mo?e zawiera? cykl, który podtrzymuje si? sam.
vector<int> computeMaximalFactory(
    const Network& network,
    const MetaboliteSet& X,
    const vector<int>& candidates
) {
    const size_t n = candidates.size();
    if (n == 0) return vector<int>();

    // Metabolity numerujemy lokalnie (0..k-1), a dalsza praca idzie po plaskich
    // tablicach (formaty CSR) zamiast po mapach napisow. Napisy sa haszowane
    // tylko raz na wystapienie. To najgor?tsza funkcja (wo?a j? m.in. ka?da
    // próba w removeBadCycles), wi?c liczy si? i czas, i liczba alokacji.
    unordered_map<string, int> idOf;
    idOf.reserve(n * 4);
    vector<int> subOff(n + 1, 0), prodOff(n + 1, 0);
    vector<int> subIds, prodIds;
    for (size_t i = 0; i < n; ++i) {
        const Reaction& r = network.reactions[candidates[i]];
        for (MetaboliteSet::const_iterator s = r.substrates.begin(); s != r.substrates.end(); ++s)
            subIds.push_back(idOf.emplace(*s, static_cast<int>(idOf.size())).first->second);
        subOff[i + 1] = static_cast<int>(subIds.size());
        for (MetaboliteSet::const_iterator p = r.products.begin(); p != r.products.end(); ++p)
            prodIds.push_back(idOf.emplace(*p, static_cast<int>(idOf.size())).first->second);
        prodOff[i + 1] = static_cast<int>(prodIds.size());
    }
    const size_t k = idOf.size();

    vector<char> inX(k, 0);   // metabolit jest w X
    for (MetaboliteSet::const_iterator x = X.begin(); x != X.end(); ++x) {
        unordered_map<string, int>::const_iterator it = idOf.find(*x);
        if (it != idOf.end()) inX[it->second] = 1;
    }

    vector<int> producersLeft(k, 0);   // ile reakcji z F produkuje metabolit
    for (size_t j = 0; j < prodIds.size(); ++j) ++producersLeft[prodIds[j]];

    // consList[consOff[m] .. consOff[m+1]) = pozycje w candidates zu?ywaj?ce m
    vector<int> consOff(k + 1, 0);
    for (size_t j = 0; j < subIds.size(); ++j) ++consOff[subIds[j] + 1];
    for (size_t m = 0; m < k; ++m) consOff[m + 1] += consOff[m];
    vector<int> consList(subIds.size());
    {
        vector<int> fillPos(consOff.begin(), consOff.end() - 1);
        for (size_t i = 0; i < n; ++i)
            for (int j = subOff[i]; j < subOff[i + 1]; ++j)
                consList[fillPos[subIds[j]]++] = static_cast<int>(i);
    }

    // Metabolit jest dost?pny, gdy jest w X albo ma jeszcze producenta w F.
    vector<char> inFactory(n, 1);
    vector<int> toRemove;
    for (size_t i = 0; i < n; ++i) {
        for (int j = subOff[i]; j < subOff[i + 1]; ++j) {
            const int m = subIds[j];
            if (!inX[m] && producersLeft[m] == 0) {
                inFactory[i] = 0;
                toRemove.push_back(static_cast<int>(i));
                break;
            }
        }
    }

    while (!toRemove.empty()) {
        const int i = toRemove.back();
        toRemove.pop_back();
        for (int j = prodOff[i]; j < prodOff[i + 1]; ++j) {
            const int p = prodIds[j];
            if (--producersLeft[p] == 0 && !inX[p]) {
                for (int c = consOff[p]; c < consOff[p + 1]; ++c) {
                    const int user = consList[c];
                    if (inFactory[user]) {
                        inFactory[user] = 0;
                        toRemove.push_back(user);
                    }
                }
            }
        }
    }

    vector<int> result;
    for (size_t i = 0; i < n; ++i)
        if (inFactory[i]) result.push_back(candidates[i]);
    return result;
}

// Maksymalna fabryka liczona po wszystkich reakcjach sieci.
vector<int> computeMaximalFactory(const Network& network, const MetaboliteSet& X) {
    vector<int> all(network.reactions.size());
    for (size_t i = 0; i < all.size(); ++i) all[i] = static_cast<int>(i);
    return computeMaximalFactory(network, X, all);
}


// ---------------------------------------------------------------------------
// Przygotowanie sieci (Sekcje 4 i 5.1)
// ---------------------------------------------------------------------------

// Zamienia nazw? metabolitu w zbiorze (je?li wyst?puje).
static void renameInSet(MetaboliteSet& s, const Metabolite& from, const Metabolite& to) {
    if (s.erase(from) > 0) s.insert(to);
}

// Zamienia nazw? metabolitu w mapie wag (je?li wyst?puje).
static void renameInWeights(map<string, int>& w, const Metabolite& from, const Metabolite& to) {
    map<string, int>::iterator it = w.find(from);
    if (it == w.end()) return;
    const int value = it->second;
    w.erase(it);
    w[to] = value;
}

// Krok 1 z Sekcji 4: ?ród?a nie s? produktami.
// Dla ka?dego ?ród?a x, które jest produktem co najmniej jednej reakcji:
//  - zmie? nazw? x na x' we WSZYSTKICH reakcjach oraz w zbiorze celów,
//  - dodaj now? reakcj? o substracie x (nowy metabolit) i produkcie x'.
void makeSourcesNotProducts(Network& network) {
    buildProducersIndex(network);

    MetaboliteSet used = network.externalMetabolites;
    used.insert(network.targets.begin(), network.targets.end());
    for (size_t i = 0; i < network.reactions.size(); ++i) {
        const Reaction& r = network.reactions[i];
        used.insert(r.substrates.begin(), r.substrates.end());
        used.insert(r.products.begin(), r.products.end());
    }

    const MetaboliteSet sources = network.externalMetabolites;
    for (MetaboliteSet::const_iterator it = sources.begin(); it != sources.end(); ++it) {
        const Metabolite x = *it;
        if (findProducingReactions(network, x).empty()) continue;

        Metabolite renamed = x + "'";
        while (used.count(renamed)) renamed += "'";
        used.insert(renamed);

        for (size_t i = 0; i < network.reactions.size(); ++i) {
            Reaction& r = network.reactions[i];
            renameInSet(r.substrates, x, renamed);
            renameInSet(r.products, x, renamed);
            renameInWeights(r.sub_weights, x, renamed);
            renameInWeights(r.prod_weights, x, renamed);
        }
        renameInSet(network.targets, x, renamed);

        Reaction feed;
        feed.rid = "zrodlo_" + x;
        feed.name = feed.rid;
        feed.substrates.insert(x);
        feed.products.insert(renamed);
        feed.sub_weights[x] = 1;
        feed.prod_weights[renamed] = 1;
        network.reactions.push_back(feed);
    }

    buildProducersIndex(network);
}

// Krok 2 z Sekcji 4: ka?da reakcja ma nale?e? do jakiej? fabryki ze ?róde?.
void removeUselessReactions(Network& network) {
    const vector<int> keep = computeMaximalFactory(network, network.externalMetabolites);

    vector<Reaction> kept;
    for (size_t i = 0; i < keep.size(); ++i) kept.push_back(network.reactions[keep[i]]);
    network.reactions.swap(kept);

    MetaboliteSet connected = network.targets;
    for (size_t i = 0; i < network.reactions.size(); ++i) {
        const Reaction& r = network.reactions[i];
        connected.insert(r.substrates.begin(), r.substrates.end());
        connected.insert(r.products.begin(), r.products.end());
    }
    MetaboliteSet sources;
    for (MetaboliteSet::const_iterator x = network.externalMetabolites.begin();
        x != network.externalMetabolites.end(); ++x) {
        if (connected.count(*x)) sources.insert(*x);
    }
    network.externalMetabolites = sources;

    buildProducersIndex(network);
}

// Sekcja 5.1: usuwanie z?ych cykli (heurystyka losowa).
// Zwraca kopi? sieci, w której zosta?y tylko reakcje z R.
// Wynik zale?y od `seed`. Je?li podano `rejectedCount`, zapisuje tam liczb? reakcji
// odrzuconych z powodu z?ego cyklu; gdy jest 0, wynik nie zale?y od kolejno?ci.
Network removeBadCycles(const Network& network, unsigned seed, int* rejectedCount = 0) {
    std::mt19937 rng(seed);
    const size_t n = network.reactions.size();

    vector<bool> queued(n, false);
    vector<int> chosen;   // R
    vector<int> pool;     // reakcje do rozwa?enia
    MetaboliteSet M;

    auto addToM = [&](const Metabolite& m) {
        if (!M.insert(m).second) return;
        const vector<int>& producers = findProducingReactions(network, m);
        for (size_t i = 0; i < producers.size(); ++i) {
            if (!queued[producers[i]]) {
                queued[producers[i]] = true;
                pool.push_back(producers[i]);
            }
        }
        };

    for (MetaboliteSet::const_iterator t = network.targets.begin(); t != network.targets.end(); ++t)
        addToM(*t);

    const MetaboliteSet noSources;
    int rejected = 0;
    while (!pool.empty()) {
        const size_t pick = rng() % pool.size();
        const int id = pool[pick];
        pool[pick] = pool.back();
        pool.pop_back();

        // Próbnie dok?adamy reakcj? do R (bez kopiowania R); z?y cykl = cofamy.
        chosen.push_back(id);
        if (!computeMaximalFactory(network, noSources, chosen).empty()) {
            chosen.pop_back();
            ++rejected;
            continue;
        }

        const MetaboliteSet& substrates = network.reactions[id].substrates;
        for (MetaboliteSet::const_iterator s = substrates.begin(); s != substrates.end(); ++s)
            addToM(*s);
    }

    std::sort(chosen.begin(), chosen.end());
    // Nie kopiujemy ca?ej sieci, ?eby zaraz wyczy?ci? jej reakcje.
    Network result;
    result.externalMetabolites = network.externalMetabolites;
    result.targets = network.targets;
    result.reactions.reserve(chosen.size());
    for (size_t i = 0; i < chosen.size(); ++i) result.reactions.push_back(network.reactions[chosen[i]]);
    buildProducersIndex(result);

    if (rejectedCount) *rejectedCount = rejected;
    return result;
}

// Pe?ne przygotowanie sieci do TRD: usuni?cie z?ych cykli, potem kroki 1 i 2
// z Sekcji 4. Wymaga ustawionych network.targets.
Network prepareNetwork(const Network& network, unsigned seed, int* rejectedCount = 0) {
    Network prepared = removeBadCycles(network, seed, rejectedCount);
    makeSourcesNotProducts(prepared);
    removeUselessReactions(prepared);
    return prepared;
}


// ---------------------------------------------------------------------------
// Algorytm TRD (Sekcja 4.5)
// ---------------------------------------------------------------------------

SetCollection TDecomp(
    const Network& network,
    const MetaboliteSet& M,
    const MetaboliteSet& A,
    bool useMinimalityPruning = true
);

SetCollection RDecomp(
    const Network& network,
    const Metabolite& metabolite,
    const MetaboliteSet& A,
    bool useMinimalityPruning = true
);

// Dekompozycja po metabolitach celu (Sekcja 4.2, pkt 1 i Lemat 8).
SetCollection TDecomp(
    const Network& network,
    const MetaboliteSet& M,
    const MetaboliteSet& A,
    bool useMinimalityPruning
) {
    SetCollection U(1, MetaboliteSet());   // {?}

    for (MetaboliteSet::const_iterator it = M.begin(); it != M.end(); ++it) {
        const Metabolite& m = *it;
        SetCollection Pm;

        if (A.count(m)) {
            Pm.push_back(MetaboliteSet());
        }
        else if (network.externalMetabolites.count(m)) {
            Pm.push_back(MetaboliteSet{ m });
        }
        else {
            const MetaboliteSet withOthers = setUnion(A, setDifference(M, MetaboliteSet{ m }));
            Pm = RDecomp(network, m, withOthers, useMinimalityPruning);
        }

        if (Pm.empty()) return SetCollection();
        U = crossUnions(U, Pm);
    }
    return minimalize(U);
}

// Dekompozycja po reakcjach (Sekcja 4.2, pkt 2 i Lemat 9).
SetCollection RDecomp(
    const Network& network,
    const Metabolite& metabolite,
    const MetaboliteSet& A,
    bool useMinimalityPruning
) {
    SetCollection P;
    const vector<int>& producers = findProducingReactions(network, metabolite);

    for (size_t i = 0; i < producers.size(); ++i) {
        if (useMinimalityPruning && !isReactionMinimal(network, producers[i], metabolite, A))
            continue;

        const Reaction& r = network.reactions[producers[i]];
        const SetCollection Ur = TDecomp(network, r.substrates, setUnion(A, r.products), useMinimalityPruning);
        P.insert(P.end(), Ur.begin(), Ur.end());
    }
    return minimalize(P);
}


// ---------------------------------------------------------------------------
// Wiele przebiegów (Sekcja 5.3) i wypisywanie wyników
// ---------------------------------------------------------------------------

// Wszystkie minimalne zbiory prekursorów celów network.targets.
// Powtarza przygotowanie sieci (seed = 0, 1, 2, ...) i TRD, a? przez `patience`
// kolejnych przebiegów nie pojawi si? nowy zbiór.
// Rzuca std::invalid_argument, gdy nie ma celów.
SetCollection enumerateMinimalPrecursorSets(
    const Network& network,
    bool useMinimalityPruning = true,
    int patience = 10,
    int maxIterations = 1000
) {
    if (network.targets.empty()) throw std::invalid_argument("Brak celow (network.targets jest puste)");

    set<MetaboliteSet> found;
    int withoutNew = 0;

    for (int iteration = 0; iteration < maxIterations && withoutNew < patience; ++iteration) {
        int rejected = 0;
        const Network prepared = prepareNetwork(network, static_cast<unsigned>(iteration), &rejected);
        const SetCollection result = TDecomp(prepared, prepared.targets, MetaboliteSet(), useMinimalityPruning);

        bool anyNew = false;
        for (size_t i = 0; i < result.size(); ++i)
            if (found.insert(result[i]).second) anyNew = true;
        withoutNew = anyNew ? 0 : withoutNew + 1;

        if (rejected == 0) break;
    }
    return minimalize(SetCollection(found.begin(), found.end()));
}

// Nazwa do wy?wietlenia: czytelna nazwa z pliku, a gdy ró?ni si? od id, z id
// w nawiasie, np. "Place0 (p0)".
static string displayName(const MetabolicNetworkData& data, const Metabolite& id) {
    map<string, string>::const_iterator it = data.places.find(id);
    if (it == data.places.end() || it->second == id) return id;
    return it->second + " (" + id + ")";
}


// ---------------------------------------------------------------------------
// NOWE: wykrywanie zbiorów opartych na cyklu bez startu
// ---------------------------------------------------------------------------
//
// Model z artyku?u (Definicja 1) dopuszcza "zasilanie wewn?trzne": metabolit
// mo?e by? produkowany i konsumowany w zamkni?tym cyklu, wi?c nic nie trzeba
// dostarczy? z zewn?trz. Taki zbiór jest poprawnym MPS w sensie artyku?u, ale
// w symulacji nie ruszy, bo cykl nie ma pocz?tku (nikt nie wytwarza pierwszej
// cz?steczki). Nie usuwamy takich zbiorów, tylko je oznaczamy.
//
// Test: zbiór X dzia?a "sekwencyjnie" (Romero i Karp, Sekcja 2.1), gdy cele
// wy?aniaj? si? z X przez propagacj? w przód: T ? Fwd(X). Je?li TRD zwróci? X,
// a T ? Fwd(X), to cz??? produkcji podtrzymuje si? cyklem. Test jest niezale?ny
// od kszta?tu cyklu (d?ugo??, zagnie?d?enie, wiele celów).

// Fwd(X): domkni?cie w przód bez zasilania wewn?trznego.
MetaboliteSet forwardClosure(const Network& net, const MetaboliteSet& X) {
    MetaboliteSet have = X;
    bool changed = true;
    while (changed) {
        changed = false;
        for (size_t i = 0; i < net.reactions.size(); ++i) {
            const Reaction& r = net.reactions[i];
            if (isSubset(r.substrates, have) && !isSubset(r.products, have)) {
                have.insert(r.products.begin(), r.products.end());
                changed = true;
            }
        }
    }
    return have;
}

// Metabolity, od których zale?? cele, a które nie s? w Fwd(X), czyli powstaj?
// tylko dzi?ki cyklowi. Idziemy wstecz od nieosi?gni?tych celów po reakcjach
// z maksymalnej fabryki dla X (tych, które model z artyku?u uznaje za wykonalne).
// Pusty wynik = zbiór dzia?a sekwencyjnie.
MetaboliteSet cycleSustained(const Network& net, const MetaboliteSet& X, const MetaboliteSet& T) {
    const MetaboliteSet fwd = forwardClosure(net, X);

    vector<bool> inFactory(net.reactions.size(), false);
    const vector<int> fmax = computeMaximalFactory(net, X);
    for (size_t i = 0; i < fmax.size(); ++i) inFactory[fmax[i]] = true;

    MetaboliteSet stuck, seen;
    vector<Metabolite> stack;
    for (MetaboliteSet::const_iterator t = T.begin(); t != T.end(); ++t)
        if (!fwd.count(*t)) stack.push_back(*t);

    while (!stack.empty()) {
        const Metabolite m = stack.back();
        stack.pop_back();
        if (!seen.insert(m).second) continue;
        if (fwd.count(m) || X.count(m)) continue;   // osi?galny normalnie
        stuck.insert(m);

        const vector<int>& producers = findProducingReactions(net, m);
        for (size_t i = 0; i < producers.size(); ++i) {
            if (!inFactory[producers[i]]) continue;
            const MetaboliteSet& subs = net.reactions[producers[i]].substrates;
            for (MetaboliteSet::const_iterator s = subs.begin(); s != subs.end(); ++s)
                stack.push_back(*s);
        }
    }
    return stuck;
}

// Wypisuje zbiory prekursorów, jeden w linii, od najmniejszych.
// `network` (oryginalna, z buildNetwork, z ustawionymi celami) s?u?y do
// sprawdzenia, czy zbiór dzia?a sekwencyjnie.
void printCollection(ostream& out, const SetCollection& sets,
    const MetabolicNetworkData& data, const Network& network, bool constrained = false) {
    if (sets.empty()) {
        if (constrained)
            out << "Brak zbiorow prekursorow (cel lub wymagane tranzycje sa nieosiagalne\n"
            << "ze zrodel przy zadanych ograniczeniach).\n";
        else
            out << "Brak zbiorow prekursorow (cel nie jest osiagalny ze zrodel).\n";
        return;
    }

    SetCollection sorted = sets;
    std::sort(sorted.begin(), sorted.end(), smallerFirst);

    int flagged = 0;
    out << "Minimalne zbiory prekursorow (" << sorted.size() << "):\n";
    for (size_t i = 0; i < sorted.size(); ++i) {
        out << "  " << (i + 1) << ". {";
        bool first = true;
        for (MetaboliteSet::const_iterator m = sorted[i].begin(); m != sorted[i].end(); ++m) {
            if (!first) out << ", ";
            out << displayName(data, *m);
            first = false;
        }
        out << "}";
        if (sorted[i].empty()) out << "  (cel osiagalny bez zadnych zrodel)";

        const MetaboliteSet stuck = cycleSustained(network, sorted[i], network.targets);
        if (!stuck.empty()) {
            ++flagged;
            out << "\n       [UWAGA: cykl bez startu. Zbior jest poprawny w modelu artykulu, ale"
                << "\n        nic nie uruchamia cyklu; podtrzymywane tylko wewnetrznie: ";
            bool f = true;
            for (MetaboliteSet::const_iterator m = stuck.begin(); m != stuck.end(); ++m) {
                if (!f) out << ", ";
                out << displayName(data, *m);
                f = false;
            }
            out << "]";
        }
        out << "\n";
    }
    if (flagged > 0)
        out << "\nOznaczone zbiory: " << flagged << " z " << sorted.size()
        << " (wymagaja inicjacji cyklu, np. po jednej czasteczce wskazanych metabolitow).\n";
}


// ===========================================================================
// CZ??? 3: ??CZNIK Z LOADEREM I MAIN
// ===========================================================================

// ---------------------------------------------------------------------------
// NOWE: ograniczenia na tranzycje (--forbid / --require)
// ---------------------------------------------------------------------------
//
// Znaczenie ogranicze? (w modelu fabryk z Sekcji 2.3 artyku?u):
//
//  * ZABRONIONA tranzycja r (--forbid) to "knock-out": r jest usuwana z sieci
//    jeszcze przed analiz?. Wynik to minimalne zbiory prekursorów sieci bez r,
//    czyli zbiory, dla których istnieje fabryka niezawieraj?ca r. Usuni?cie
//    reakcji robi sie? mniejsz?, wi?c ta opcja przyspiesza ca?y algorytm.
//    Metabolit, który po usuni?ciu r nie ma ju? producenta i nie jest ?ród?em,
//    jest nieosi?galny (nie zostaje ?ród?em "za darmo").
//
//  * WYMAGANA tranzycja r (--require) ma by? wykonalna: istnieje fabryka z X do
//    celów, która zawiera r. Fabryka F zawiera r wtedy i tylko wtedy, gdy
//    substraty r s? dost?pne, wi?c wystarczy doda? Subs(r) do zbioru celów
//    i policzy? zwyk?e MPS dla T ? Subs(r). Nie potrzeba osobnego algorytmu
//    ani filtrowania wyniku, koszt to jeden przebieg TRD, tak jak bez opcji.
//    Wyniki to zbiory minimalne przy tym warunku (nie musz? by? MPS samego T,
//    bo wymuszenie r mo?e wymaga? dodatkowych prekursorów).
//    Uwaga: wymagana tranzycja ma by? wykonalna, a nie musi by? potrzebna do
//    wytworzenia celów (model fabryk nie wymaga, by ka?da reakcja by?a u?yteczna).

// Przepisuje dane z loadera do struktury Network u?ywanej przez TRD.
// Pomijane: reakcje bez substratów (wej?ciowe), bez produktów (uj?cia)
// i zabronione. Kopiowane s? tylko id i zbiory substratów/produktów, bez wag
// i nazw, które TRD ignoruje (mniej pami?ci i mniej kopiowania w ka?dym
// przebiegu przygotowania sieci).
Network buildNetwork(const MetabolicNetworkData& data,
    const set<string>& forbidden = set<string>()) {
    Network net;
    net.reactions.reserve(data.reactions.size());

    for (map<string, Reaction>::const_iterator it = data.reactions.begin();
        it != data.reactions.end(); ++it) {
        const Reaction& src = it->second;
        if (src.substrates.empty() || src.products.empty()) continue;
        if (!forbidden.empty() && forbidden.count(src.rid)) continue;

        net.reactions.push_back(Reaction());
        Reaction& r = net.reactions.back();
        r.rid = src.rid;
        r.substrates = src.substrates;
        r.products = src.products;
    }

    net.externalMetabolites = data.sources;
    buildProducersIndex(net);
    return net;
}

// Wymusza wykonalno?? tranzycji: dodaje ich substraty do celów sieci
// (patrz opis wy?ej). Jedno przej?cie po reakcjach. Rzuca std::invalid_argument,
// gdy którego? id nie ma w sieci (np. zosta? zabroniony lub pomini?ty).
void requireReactions(Network& network, const set<string>& required) {
    if (required.empty()) return;

    set<string> seen;
    for (size_t i = 0; i < network.reactions.size(); ++i) {
        const Reaction& r = network.reactions[i];
        if (!required.count(r.rid)) continue;
        seen.insert(r.rid);
        network.targets.insert(r.substrates.begin(), r.substrates.end());
    }
    for (set<string>::const_iterator it = required.begin(); it != required.end(); ++it)
        if (!seen.count(*it))
            throw std::invalid_argument("Wymagana tranzycja " + *it + " nie wystepuje w sieci");
}

// Zamienia id lub nazw? miejsca podan? przez u?ytkownika na id metabolitu.
static Metabolite resolveMetabolite(const MetabolicNetworkData& data, const string& token) {
    const string t = MetabolicNetworkData::trim(token);
    if (data.places.count(t)) return t;
    map<string, string>::const_iterator it = data.name_to_pid.find(t);
    if (it != data.name_to_pid.end()) return it->second;
    throw std::invalid_argument("Nie znaleziono celu: " + t);
}

// Zamienia id (t5), numer (5) albo nazw? tranzycji z pliku na id tranzycji.
static string resolveReaction(const MetabolicNetworkData& data, const string& token) {
    const string t = MetabolicNetworkData::trim(token);
    if (data.reactions.count(t)) return t;
    if (MetabolicNetworkData::is_digits(t) && data.reactions.count("t" + t)) return "t" + t;
    for (map<string, Reaction>::const_iterator it = data.reactions.begin();
        it != data.reactions.end(); ++it)
        if (it->second.name == t) return it->first;
    throw std::invalid_argument("Nie znaleziono tranzycji: " + t);
}

// Nazwa tranzycji do wy?wietlenia, np. "Reakcja5 (t5)".
static string displayReaction(const MetabolicNetworkData& data, const string& rid) {
    map<string, Reaction>::const_iterator it = data.reactions.find(rid);
    if (it == data.reactions.end() || it->second.name == rid) return rid;
    return it->second.name + " (" + rid + ")";
}

// Dzieli list? "a,b c" na elementy (przecinki i bia?e znaki), pomija puste.
static void splitList(const string& text, vector<string>& out) {
    string cur;
    for (size_t i = 0; i <= text.size(); ++i) {
        const char c = i < text.size() ? text[i] : ',';
        if (c == ',' || std::isspace(static_cast<unsigned char>(c))) {
            if (!cur.empty()) out.push_back(cur);
            cur.clear();
        }
        else {
            cur += c;
        }
    }
}

static void printUsage() {
    cout << "Wyznaczanie minimalnych zbiorow prekursorow (algorytm TRD)\n"
        << "\n"
        << "Uzycie:  program plik.pnt cel1 [cel2 ...] [--require t1,t2] [--forbid t3,t4]\n"
        << "  plik.pnt   siec Petriego (miejsca = metabolity, tranzycje = reakcje)\n"
        << "  cel        id miejsca (np. p12) albo jego nazwa z pliku (np. Place12)\n"
        << "  --require, -r  tranzycje, ktore musza byc wykonalne w MPS (id t5, numer 5\n"
        << "                 albo nazwa); lista po przecinku, opcje mozna powtarzac\n"
        << "  --forbid,  -f  tranzycje, ktorych MPS nie moze uzywac (usuwane z sieci)\n"
        << "\n"
        << "Bez argumentow program zapyta o nazwe pliku, cele i ograniczenia.\n";
}

int main(int argc, char* argv[]) {
    try {
        vector<string> positional, requireTokens, forbidTokens;
        bool interactiveConstraints = true;   // pytaj o ograniczenia tylko gdy nie podano flag

        for (int i = 1; i < argc; ++i) {
            const string a = argv[i];
            if (a == "--help" || a == "-h" || a == "/?") {
                printUsage();
                return 0;
            }

            vector<string>* dest = 0;
            string value;
            bool isOption = false;
            if (a == "--require" || a == "-r" || a == "--forbid" || a == "-f") {
                isOption = true;
                dest = (a == "--require" || a == "-r") ? &requireTokens : &forbidTokens;
                if (i + 1 >= argc) throw std::invalid_argument("Opcja " + a + " wymaga wartosci");
                value = argv[++i];
            }
            else if (a.compare(0, 10, "--require=") == 0) {
                isOption = true; dest = &requireTokens; value = a.substr(10);
            }
            else if (a.compare(0, 9, "--forbid=") == 0) {
                isOption = true; dest = &forbidTokens; value = a.substr(9);
            }
            else if (a.size() > 2 && a[0] == '-' && a[1] == '-') {
                throw std::invalid_argument("Nieznana opcja: " + a + " (pomoc: --help)");
            }

            if (isOption) {
                splitList(value, *dest);
                interactiveConstraints = false;
            }
            else {
                positional.push_back(a);
            }
        }

        string plik;
        if (!positional.empty()) {
            plik = positional[0];
        }
        else {
            cout << "Podaj nazwe pliku: ";
            getline(cin, plik);
            plik = MetabolicNetworkData::trim(plik);
        }

        const MetabolicNetworkData siec = load_network(plik);

        cout << "wczytano plik: " << plik << "\n";
        cout << "miejsca:   " << siec.places.size() << "\n";
        cout << "tranzycje:  " << siec.reactions.size() << "\n";
        cout << "zrodla:   " << siec.sources.size() << "\n";

        vector<string> tokens(positional.begin() + (positional.empty() ? 0 : 1), positional.end());
        if (tokens.empty()) {
            cout << "Podaj cele (id lub nazwy oddzielone spacjami): ";
            string line;
            getline(cin, line);
            istringstream iss(line);
            string token;
            while (iss >> token) tokens.push_back(token);

            if (!tokens.empty() && interactiveConstraints) {
                cout << "Tranzycje wymagane (Enter = brak): ";
                getline(cin, line);
                splitList(line, requireTokens);
                cout << "Tranzycje zabronione (Enter = brak): ";
                getline(cin, line);
                splitList(line, forbidTokens);
            }
        }
        if (tokens.empty()) {
            cout << "Nie podano celu.\n";
            return 0;
        }

        // Rozwiazanie tranzycji na id i sprawdzenie spojnosci ograniczen.
        set<string> required, forbidden;
        for (size_t i = 0; i < requireTokens.size(); ++i) {
            const string rid = resolveReaction(siec, requireTokens[i]);
            const Reaction& r = siec.reactions.find(rid)->second;
            if (r.substrates.empty() || r.products.empty())
                throw std::invalid_argument("Tranzycja " + rid
                    + " nie ma substratow lub produktow i jest pomijana w analizie");
            required.insert(rid);
        }
        for (size_t i = 0; i < forbidTokens.size(); ++i) {
            const string rid = resolveReaction(siec, forbidTokens[i]);
            const Reaction& r = siec.reactions.find(rid)->second;
            if (r.substrates.empty() || r.products.empty()) {
                cerr << "Ostrzezenie: tranzycja " << rid
                    << " nie ma substratow lub produktow, zakaz pominiety\n";
                continue;
            }
            if (required.count(rid))
                throw std::invalid_argument("Tranzycja " + rid + " jest jednoczesnie wymagana i zabroniona");
            forbidden.insert(rid);
        }

        Network network = buildNetwork(siec, forbidden);
        for (size_t i = 0; i < tokens.size(); ++i)
            network.targets.insert(resolveMetabolite(siec, tokens[i]));

        cout << "cele:      ";
        for (MetaboliteSet::const_iterator t = network.targets.begin(); t != network.targets.end(); ++t)
            cout << displayName(siec, *t) << " ";
        cout << "\n";
        if (!required.empty()) {
            cout << "wymagane:  ";
            for (set<string>::const_iterator r = required.begin(); r != required.end(); ++r)
                cout << displayReaction(siec, *r) << " ";
            cout << "\n";
        }
        if (!forbidden.empty()) {
            cout << "zabronione: ";
            for (set<string>::const_iterator r = forbidden.begin(); r != forbidden.end(); ++r)
                cout << displayReaction(siec, *r) << " ";
            cout << "\n";
        }
        cout << "\n";

        requireReactions(network, required);   // rozszerza cele o substraty wymaganych tranzycji

        printCollection(cout, enumerateMinimalPrecursorSets(network), siec, network,
            !required.empty() || !forbidden.empty());
    }
    catch (const exception& e) {
        cerr << "Blad: " << e.what() << "\n";
        return 1;
    }

    return 0;
}
