// Copyright (C) 2022  The COLA Authors
// COLA is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.

// COLA is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.

// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <http://www.gnu.org/licenses/>.

#include "../util/helpers.hpp"

#include <functional>
#include <set>
#include <utility>

#include <spot/twaalgos/hoa.hh>
#include <spot/misc/optionmap.hh>


namespace helpers
{
    /// order of (SCC index, SCC size) pairs in the decomposer's priority
    /// queue: larger SCCs are popped first, SCCs of the same size by
    /// decreasing index; a strict weak ordering (a reflexive comparator such
    /// as <= is undefined behaviour in std::priority_queue, #57)
    struct scc_size_order
    {
        bool operator()(const std::pair<unsigned, unsigned>& scc_i,
                        const std::pair<unsigned, unsigned>& scc_j) const
        {
            return scc_i.second < scc_j.second ||
                (scc_i.second == scc_j.second && scc_i.first < scc_j.first);
        }
    };

    class decomposer
    {
        private:
        // the NBA to be decomposed
        spot::twa_graph_ptr &nba_;

        int num_nbas_;

        spot::twa_graph_ptr
        make_twa_with_scc(spot::scc_info& si, std::set<unsigned> sccs, std::vector<bool>& reach_sccs, bool nonacc_pred = false);

        public:
        decomposer(spot::twa_graph_ptr &nba)
        : nba_(nba),
          num_nbas_(0)
        {
            // num_nbas_ = om.get(NUM_NBA_DECOMPOSED);
        }

        std::vector<spot::twa_graph_ptr>
        run(bool nonacc_pred = false, bool merge_iwa = false, bool merge_det = false);

    };
}
